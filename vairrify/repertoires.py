"""Data preparation: load a tcrio dataset, inspect and clean metadata, and flag failed repertoires.

`Repertoires` holds one row per repertoire: its metadata, its depth, and the features every
analysis uses, from one feature block or several side by side (e.g. general repertoire properties).
It never changes once made: `with_metadata` returns a new one, so re-running a notebook cell can't
leave stale state behind. `design()` fixes the variables and the samples and hands over to
`StudyDesign` for the analyses.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import TYPE_CHECKING, Optional, Sequence

if TYPE_CHECKING:
    from .design import StudyDesign

import numpy as np
import polars as pl
from tcr_io.dataset import Dataset

from .features import FEATURE_BLOCKS
from .qc import QCResult, flag_repertoires


def kind(s: pl.Series) -> str:
    # Numbers are continuous, everything else categorical; cast in with_metadata to change it.
    return "continuous" if s.dtype.is_numeric() else "categorical"


@dataclass(frozen=True)
class Repertoires:
    """Immutable container for a loaded ``tcrio`` dataset, its metadata, and chosen feature blocks.

    Attributes:
        name: Dataset directory name.
        locus: Receptor locus selected at load (e.g. ``"TRB"``, ``"IGH"``).
        features: Names of the loaded feature blocks.
        metadata: Polars DataFrame with one row per repertoire in dataset order, including
            auto-added ``log10_clonotypes`` and ``random_control`` columns.
        clonotypes: 1D float array of unique clonotype counts per repertoire (``NaN`` if missing).
        X: 2D float array of shape ``(n_repertoires, n_features)`` concatenating all loaded blocks.
        feature_names: Column names corresponding to ``X``.
        block_of: 1D array mapping each column of ``X`` to its feature block name.
        seed: Random seed used for ``random_control`` and downstream stochastic analyses.
    """

    name: str
    locus: str
    features: list[str]                     # the feature blocks every analysis uses
    metadata: pl.DataFrame                  # one row per repertoire, in dataset order
    clonotypes: np.ndarray                  # unique clonotypes per repertoire; NaN without this locus
    X: np.ndarray                           # repertoires x features, the blocks side by side
    feature_names: list[str]
    block_of: np.ndarray                    # each feature's block
    dataset: Dataset = field(repr=False)
    seed: int = 0

    # --- 1. load ----------------------------------------------------------------------------

    @classmethod
    def load(cls, path: str | Path, locus: str, features: str | Sequence[str], *,
             seed: int = 0, run_operations: bool = True) -> "Repertoires":
        """Load metadata, sequencing depth, and feature blocks from an ingested ``tcrio`` dataset.

        Two helper metadata columns are added automatically: ``log10_clonotypes`` (log10 unique
        clonotype count; pass in ``other_technical`` to include depth as a covariate) and
        ``random_control`` (three random groups ``r1``/``r2``/``r3``, always included as a
        negative control).

        Args:
            path: Path to a ``tcrio`` dataset directory created by ``DatasetIngester``.
            locus: Receptor locus to audit (e.g. ``"TRB"``, ``"TRA"``, ``"IGH"``).
            features: Single feature block name or sequence of block names (see
                ``vf.feature_blocks()``).
            seed: Random seed for ``random_control``, PERMANOVA permutations, and CV folds.
            run_operations: If ``True``, automatically run any missing or outdated ``tcrio``
                operations required by ``features``.

        Returns:
            Immutable ``Repertoires`` object ready for ``overview()``, ``with_metadata()``,
            ``qc()``, and ``design()``.
        """
        features = [features] if isinstance(features, str) else list(features)
        if unknown := [b for b in features if b not in FEATURE_BLOCKS]:
            raise ValueError(f"unknown feature block(s) {unknown}; see vf.feature_blocks()")
        path = Path(path)
        ds = Dataset(path).select_locus(locus)
        rep_ids = ds.repertoire_meta.select("repertoire_id")
        metadata = (rep_ids.join(ds.full_repertoire_meta, on="repertoire_id", how="left")
                    .join(ds.full_patient_meta, on="patient_id", how="left")
                    .drop(pl.selectors.by_dtype(pl.List)))
        clonotypes = rep_ids.join(ds.repertoire_counts, on="repertoire_id", how="left")["n_clonotypes"].cast(pl.Float64).to_numpy()
        with np.errstate(divide="ignore", invalid="ignore"):
            metadata = metadata.with_columns(
                pl.Series("log10_clonotypes", np.log10(clonotypes)),
                pl.Series("random_control", np.random.default_rng(seed).choice(["r1", "r2", "r3"], metadata.height)),
            )
        tables = [rep_ids.join(FEATURE_BLOCKS[b].read(ds, run_operations=run_operations), on="repertoire_id", how="left")
                  .drop("repertoire_id") for b in features]
        reps = cls(path.name, locus, features, metadata, clonotypes, np.hstack([t.to_numpy() for t in tables]),
                   [c for t in tables for c in t.columns], np.repeat(features, [t.width for t in tables]), ds, seed)
        print(f"{reps.name} {locus}: {metadata.height} repertoires, {int(reps.present.sum())} with "
              f"{' + '.join(features)} ({len(reps.feature_names)} features), {metadata.width} metadata columns")
        return reps

    @property
    def ids(self) -> np.ndarray:
        """1D array of ``repertoire_id`` values in dataset order."""
        return self.metadata["repertoire_id"].to_numpy()

    @property
    def present(self) -> np.ndarray:
        """Repertoires with every feature for this locus."""
        return np.isfinite(self.X).all(axis=1) & np.isfinite(self.clonotypes) & (self.clonotypes > 0)

    def profile(self) -> np.ndarray:
        """The features as QC, PCA and the variance analysis see them: each block's profile
        (e.g. log1p counts, L2-normalised per repertoire for gene usage)."""
        parts = []
        for b in self.features:
            X, profile = self.X[:, self.block_of == b], FEATURE_BLOCKS[b].profile
            parts.append(profile(X, self.clonotypes) if profile else X)
        return np.hstack(parts)

    def weights(self, X: np.ndarray) -> np.ndarray:
        """Per feature, 1 / sqrt(how many features of its block vary in `X`, the repertoires analysed): applied to
        standardised features, every block counts equally. A feature that doesn't vary (e.g. an HLA allele nobody
        carries) adds nothing, so it mustn't count towards its block's size either; it gets weight 0."""
        varies = np.nanstd(X, axis=0) > 0
        counts = {b: varies[self.block_of == b].sum() for b in self.features}
        return np.array([1 / np.sqrt(counts[b]) if counts[b] and v else 0.0 for b, v in zip(self.block_of, varies)])

    # --- 2. inspect -------------------------------------------------------------------------

    def overview(self) -> pl.DataFrame:
        """Summarise every metadata column.

        Returns:
            Polars DataFrame with columns ``column``, ``kind`` (``"continuous"`` or
            ``"categorical"``), ``dtype``, ``distinct``, ``nulls``, ``examples``, and
            ``varies within patient``.
        """
        md = self.metadata
        return pl.DataFrame([
            {
                "column": c,
                "kind": kind(md[c]),
                "dtype": str(md[c].dtype),
                "distinct": md[c].drop_nulls().n_unique(),
                "nulls": md[c].null_count(),
                "examples": ", ".join(str(x) for x in md[c].drop_nulls().unique(maintain_order=True).head(4).to_list()),
                "varies within patient": (bool(md.group_by("patient_id").agg(pl.col(c).n_unique())[c].max() > 1)
                                          if c != "patient_id" else None),
            }
            for c in md.columns
        ])

    # --- 3. clean up ------------------------------------------------------------------------

    def with_metadata(self, *exprs: pl.Expr, **named: pl.Expr) -> "Repertoires":
        """Return a new ``Repertoires`` with added or transformed metadata columns.

        Accepts the same positional and keyword Polars expressions as
        ``polars.DataFrame.with_columns``.

        Args:
            *exprs: Polars expressions evaluated against ``self.metadata``.
            **named: Named Polars expressions aliased to their keyword names.

        Returns:
            New ``Repertoires`` instance (does not mutate ``self``).
        """
        return replace(self, metadata=self.metadata.with_columns(*exprs, **named))

    # --- 4. QC ------------------------------------------------------------------------------

    def qc(self, *, min_clonotypes: int = 1000, max_zero: int = 10, outlier_iqr: float = 3) -> QCResult:
        """Flag low-depth, missing-gene, and atypical-profile repertoires.

        Args:
            min_clonotypes: Repertoires with fewer unique clonotypes are flagged ``"low depth"``
                (hard failure).
            max_zero: Repertoires with more than ``max_zero`` unobserved genes in gene-usage
                blocks are flagged ``"missing genes"`` (hard failure).
            outlier_iqr: Repertoires whose distance to the typical profile exceeds
                ``Q3 + outlier_iqr * IQR`` are flagged ``"atypical profile"`` (advisory).

        Returns:
            ``QCResult`` with ``table``, ``failed``, ``atypical``, and ``flagged``.
        """
        return flag_repertoires(self, min_clonotypes=min_clonotypes, max_zero=max_zero, outlier_iqr=outlier_iqr)

    # --- 5-6. variables and samples ---------------------------------------------------------

    def design(self, *, label: str, batch: Optional[str], other_technical: Sequence[str] = (),
               covariates: Sequence[str] = (), controls: Sequence[str] = (), exclude: Sequence[str] = (),
               covariate_missing: str = "level", min_level_size: int = 5) -> StudyDesign:
        """Fix variable roles and lock the analysed sample set for Stage 3 analyses.

        Args:
            label: Categorical metadata column representing the prediction target.
            batch: Categorical metadata column representing the primary technical grouping, or
                ``None`` if no batch variable is available.
            other_technical: Additional technical metadata columns (e.g. ``["log10_clonotypes"]``).
            covariates: Biological metadata columns (e.g. ``["age", "sex"]``).
            controls: Negative-control metadata columns (``"random_control"`` is always added).
            exclude: Repertoire IDs to exclude (typically ``qc.failed``).
            covariate_missing: Handling of missing categorical covariates: ``"level"`` encodes
                missing values as ``"unknown"``; ``"drop"`` excludes those repertoires from PCA
                and variance analysis.
            min_level_size: Categorical covariate/control levels with fewer than ``min_level_size``
                repertoires are merged into ``"other"``.

        Returns:
            ``StudyDesign`` ready for ``balance()``, ``pca()``, ``variance()``, ``baseline()``,
            ``within_batch()``, and ``shap()``.
        """
        from .design import StudyDesign

        return StudyDesign.build(
            self, label=label, batch=batch, other_technical=list(other_technical), covariates=list(covariates),
            controls=list(controls), exclude=list(exclude), covariate_missing=covariate_missing,
            min_level_size=min_level_size,
        )
