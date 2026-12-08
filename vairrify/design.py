"""Study design: a fixed choice of variables and samples, and the analyses run on it.

Variables are grouped into repertoire-shaping roles: technical factors (`batch`, `other_technical`),
the target `label` a model would predict, biological `covariates` (age, sex, ancestry, ...), and
negative `controls` that should explain nothing. A variable's kind follows its dtype: numbers are
continuous, everything else categorical.

Samples: repertoires with every feature and a label and batch value, not excluded by QC. A
patient's repertoires all stay: the baseline classifier's random folds keep them together, but
PERMANOVA's permutations treat them as independent. PCA and variance also drop repertoires missing
a continuous variable, and with `covariate_missing="drop"` those missing a categorical covariate.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Mapping, Optional, Sequence

import numpy as np
import polars as pl
from scipy import stats

from . import baseline as _baseline
from . import stat_utils as su
from . import variance as _variance
from .repertoires import Repertoires, kind
from .results import Result


@dataclass(frozen=True, repr=False)
class BalanceResult(Result):
    """Cross-tabulation of repertoires across batches and label levels.

    Attributes:
        table: Polars DataFrame with columns ``<batch>``, one count column per label level,
            and ``batch type`` (``"mixed-label"`` or ``"single-label"``).
        batch: Name of the batch column.
        label: Name of the label column.
        cramers_v: Bias-corrected Cramér's V between batch and label.
        chi2_p: Chi-square test p-value for independence of batch and label.
        design: Qualitative balance rating: ``"balanced"`` (V < 0.1), ``"imbalanced"``
            (0.1 <= V < 0.5), or ``"confounded"`` (V >= 0.5).
    """

    batch: str
    label: str
    cramers_v: float
    chi2_p: float
    design: str          # balanced / imbalanced / confounded


@dataclass(frozen=True)
class StudyDesign:
    """Locked variable roles and sample set on which all Stage 3 audit analyses run.

    Create via ``reps.design(...)`` rather than instantiating directly.

    Attributes:
        repertoires: Underlying ``Repertoires`` object.
        roles: Mapping from metadata column name to role (``"technical"``, ``"label"``,
            ``"covariate"``, or ``"control"``).
        kinds: Mapping from metadata column name to ``"categorical"`` or ``"continuous"``.
        label: Target label column name.
        batch: Primary batch column name, or ``None``.
        metadata: Polars DataFrame for all repertoires with rare covariate/control levels
            merged into ``"other"``.
        keep: Boolean mask of repertoires included in the locked sample set.
        excluded: Boolean mask of repertoires excluded by ``exclude=``.
    """

    repertoires: Repertoires
    roles: Mapping[str, str]             # variable -> technical / label / covariate / control
    kinds: Mapping[str, str]             # variable -> categorical / continuous
    label: str
    batch: Optional[str]
    metadata: pl.DataFrame               # all repertoires; rare covariate / control levels merged into "other"
    keep: np.ndarray                     # the analysed repertoires
    excluded: np.ndarray                 # excluded by QC
    structure: su.Design = field(repr=False)  # PCA / variance: their profiles (standardised, blocks weighted) and metadata

    # --- 5. variables / 6. samples ----------------------------------------------------------

    @classmethod
    def build(cls, reps: Repertoires, *, label, batch, other_technical, covariates, controls, exclude,
              covariate_missing, min_level_size) -> "StudyDesign":
        md = reps.metadata
        roles = {}
        for role, group in [("technical", ([batch] if batch else []) + other_technical),
                            ("label", [label]), ("covariate", covariates), ("control", controls + ["random_control"])]:
            for v in group:
                if v in roles:
                    raise ValueError(f"{v!r} is listed as both {roles[v]} and {role}")
                if v not in md.columns:
                    raise ValueError(f"{v!r} is not a metadata column; see overview()")
                roles[v] = role
        kinds = {v: kind(md[v]) for v in roles}
        for v in [label, batch]:
            if v and kinds[v] != "categorical":
                raise ValueError(f"{v!r} must be categorical; cast it with with_metadata(pl.col({v!r}).cast(pl.String))")

        excluded = np.isin(reps.ids, list(exclude)) & reps.present
        keep = reps.present & ~excluded & md[label].is_not_null().to_numpy()
        if batch:
            keep &= md[batch].is_not_null().to_numpy()

        # merge rare covariate / control levels into "other"
        analysis_md = md
        for v in [c for c in roles if kinds[c] == "categorical" and roles[c] in ("covariate", "control")]:
            counts = md.filter(pl.Series(keep)).group_by(v).len()
            rare = counts.filter((pl.col("len") < min_level_size) & pl.col(v).is_not_null())[v].to_list()
            if rare:
                print(f"{v}: merging {len(rare)} level(s) with < {min_level_size} repertoires into 'other': {rare}")
                analysis_md = analysis_md.with_columns(
                    pl.when(pl.col(v).is_in(rare)).then(pl.lit("other")).otherwise(pl.col(v).cast(pl.String)).alias(v))

        structure, dropped = _variance.prepare(reps.profile()[keep], analysis_md.filter(pl.Series(keep)),
                                               [v for v in roles if kinds[v] == "continuous"],
                                               [v for v in roles if kinds[v] == "categorical"], covariate_missing)
        for v in dropped:
            print(f"{v!r} left out of PCA / variance: a single level left")
        structure = structure.with_X(su.standardize(structure.X) * reps.weights(structure.X))
        return cls(reps, roles, kinds, label, batch, analysis_md, keep, excluded, structure)

    @property
    def variables(self) -> list[str]:
        """The variables in the variance analysis (all of them, unless one was left with a single level)."""
        return [v for v in self.roles if v in self.structure.variables]

    def summary(self) -> pl.DataFrame:
        """Summarise each variable's role, kind, distinct/missing counts, and PVCA handling.

        Returns:
            Polars DataFrame with columns ``variable``, ``role``, ``kind``, ``distinct``,
            ``nulls``, and ``PVCA`` (``"binned"`` or ``"as is"``).
        """
        md = self.repertoires.metadata
        return pl.DataFrame({
            "variable": list(self.roles),
            "role": list(self.roles.values()),
            "kind": [self.kinds[v] for v in self.roles],
            "distinct": [md[v].drop_nulls().n_unique() for v in self.roles],
            "nulls": [md[v].null_count() for v in self.roles],
            "PVCA": ["binned" if self.kinds[v] == "continuous" else "as is" for v in self.roles],
        })

    def samples(self) -> pl.DataFrame:
        """Report repertoire and patient counts retained at each filtering stage.

        Returns:
            Polars DataFrame with columns ``step`` and ``repertoires``.
        """
        reps = self.repertoires
        present = reps.present
        return pl.DataFrame([
            ("all repertoires", reps.metadata.height),
            (f"with {reps.locus} data for every feature", int(present.sum())),
            ("not excluded by QC", int((present & ~self.excluded).sum())),
            (f"analysed: has {self.label!r}" + (f" and {self.batch!r}" if self.batch else ""), int(self.keep.sum())),
            ("  of which patients", self.metadata.filter(pl.Series(self.keep))["patient_id"].n_unique()),
            ("PCA / variance: no missing continuous values", self.structure.n),
        ], schema=["step", "repertoires"], orient="row")

    # --- 7. balance -------------------------------------------------------------------------

    def balance(self) -> BalanceResult:
        """Cross-tabulate repertoires per batch and label level and quantify confounding.

        Computes bias-corrected Cramér's V (``balanced`` < 0.1 <= ``imbalanced`` < 0.5 <=
        ``confounded``) and marks each batch as ``mixed-label`` or ``single-label``. Only
        mixed-label batches allow a within-batch evaluation.

        Returns:
            ``BalanceResult`` with ``table``, ``cramers_v``, ``chi2_p``, and ``design``.
        """
        if not self.batch:
            raise ValueError("no batch set")
        md = self.metadata.filter(pl.Series(self.keep))
        wide = md.group_by(self.batch, self.label).len().pivot(on=self.label, index=self.batch, values="len").fill_null(0)
        levels = sorted(c for c in wide.columns if c != self.batch)
        counts = wide.select(levels).to_numpy()
        table = (wide.select(self.batch, *levels)
                 .with_columns(pl.Series("batch type", np.where((counts > 0).sum(axis=1) > 1, "mixed-label", "single-label")))
                 .sort("batch type", self.batch))
        v = su.cramers_v(md[self.batch].to_numpy(), md[self.label].to_numpy())
        p = stats.chi2_contingency(counts)[1] if min(counts.shape) > 1 else np.nan
        return BalanceResult(table, self.batch, self.label, v, p,
                             "balanced" if v < 0.1 else ("imbalanced" if v < 0.5 else "confounded"))

    # --- 8-9. structure ---------------------------------------------------------------------

    def pca(self, n_components: int = 10, block: Optional[str] = None) -> _variance.PCAResult:
        """Run PCA on the standardised, block-weighted feature matrix.

        Args:
            n_components: Maximum number of principal components to compute.
            block: Optional single feature block name to analyse on its own. If ``None``,
                all loaded blocks are analysed together with equal total variance per block.

        Returns:
            ``PCAResult`` with loadings ``table``, per-repertoire ``scores``, ``explained``
            variance ratios, and ``block_shares``.
        """
        return _variance.pca(self, n_components, block)

    def variance(self, *, permutations: int = 999, pvca_bins: Optional[Mapping[str, Sequence[float]]] = None,
                 pvca_n_bins: int = 4) -> _variance.VarianceResult:
        """Quantify how much feature variation each metadata variable explains.

        Runs PVCA (Python port of ``pvca::pvcaBatchAssess`` without ``vsn2`` normalisation;
        requires at least two features) alongside PERMANOVA (``vegan::adonis2``, R² alone
        and adjusted for all other variables).

        Args:
            permutations: Number of permutations for PERMANOVA p-values.
            pvca_bins: Optional mapping of continuous variable names to explicit bin edges
                for PVCA (e.g. ``{"age": [0, 20, 40, 60, float("inf")]}``).
            pvca_n_bins: Number of quantile bins used for continuous variables not in
                ``pvca_bins``.

        Returns:
            ``VarianceResult`` with ``table`` (``variable``, ``role``, ``kind``, ``PVCA share``,
            ``R² alone``, ``R² adjusted``, ``p adjusted``), ``pvca``, ``n_pcs``, and ``model_r2``.
        """
        return _variance.variance(self, permutations=permutations, pvca_bins=pvca_bins or {}, pvca_n_bins=pvca_n_bins)

    # --- 10-11. baseline classifier, within batch -------------------------------------------

    def baseline(self, *, cv_column: Optional[str] = None, rf: Any = None, min_class_size: int = 10,
                 cv_repeats: int = 3) -> _baseline.BaselineResult:
        """Fit an out-of-fold random-forest baseline classifier for label, batch, and control classes.

        Each categorical class is predicted one-versus-rest. By default uses 400 trees,
        ``max_features=0.05``, ``max_depth=10``, and ``class_weight="balanced_subsample"``.

        Args:
            cv_column: Optional metadata column containing pre-defined cross-validation fold
                IDs (e.g. a downstream model's splits). If ``None``, uses 3-fold
                ``StratifiedGroupKFold`` grouped by ``patient_id`` and stratified on
                ``batch x label``, repeated ``cv_repeats`` times.
            rf: Optional scikit-learn classifier overriding ``default_forest()``.
            min_class_size: Skip classes with fewer than ``min_class_size`` positive or
                negative repertoires.
            cv_repeats: Number of random CV repeats to average when ``cv_column`` is ``None``.

        Returns:
            ``BaselineResult`` with ``table`` (``variable``, ``role``, ``class``, ``n``,
            ``positives``, ``auc``, ``ap``) and per-class out-of-fold ``fits``.
        """
        return _baseline.baseline(self, cv_column=cv_column, rf=rf, min_class_size=min_class_size, cv_repeats=cv_repeats)

    def within_batch(self, base: _baseline.BaselineResult, *, min_group_class_size: int = 5) -> pl.DataFrame:
        """Compare out-of-fold baseline AUC across all batches vs. inside mixed-label batches.

        Args:
            base: ``BaselineResult`` returned by ``design.baseline()``.
            min_group_class_size: Minimum number of both positive and negative repertoires
                a batch must hold to be included as a mixed-label batch for a class.

        Returns:
            Polars DataFrame with columns ``class``, ``all batches``, ``within batch``
            (sample-size-weighted mean AUC across eligible mixed-label batches, or ``null``
            if none qualify), ``mixed-label batches``, and ``batches with class``.
        """
        return _baseline.within_batch(self, base, min_group_class_size=min_group_class_size)

    def shap(self, base: _baseline.BaselineResult, target: Optional[str] = None, top: int = 15) -> _baseline.ShapResult:
        """Compute out-of-fold TreeSHAP feature importances for one label class.

        Args:
            base: ``BaselineResult`` returned by ``design.baseline()``.
            target: Label class to explain. If ``None``, selects the label class with the
                highest baseline ROC AUC.
            top: Number of top features to keep in ``table`` and per-repertoire arrays.

        Returns:
            ``ShapResult`` with ``table`` (``feature``, ``mean_abs_shap``,
            ``value-SHAP correlation``, ``association``) and per-repertoire arrays for
            ``vf.plots.shap_beeswarm``.
        """
        return _baseline.shap_importance(self, base, target=target, top=top)
