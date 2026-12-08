"""Feature blocks: per-repertoire tables the audit can use, and where each comes from in tcrio.

A block is one tcrio result read as one row per repertoire. "technical" blocks capture general
repertoire properties shaped by technical bias (gene usage, VJ pairing, VDJ recombination statistics,
depth); "biological" blocks capture biological confounders such as inferred HLA carriage. An analysis
uses one block, or several side by side.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Optional
import warnings

import numpy as np
import polars as pl
from tcr_io import operations as ops
from tcr_io.dataset import Dataset
from tcr_io.structure import Artifact


def gene_usage_profile(freq: np.ndarray, clonotypes: np.ndarray) -> np.ndarray:
    """Transform gene frequencies into a log1p-count, L2-normalised profile per repertoire.

    Args:
        freq: Repertoires x genes matrix of clonotype usage frequencies.
        clonotypes: Total unique clonotypes per repertoire.

    Returns:
        Array of shape ``freq.shape`` with ``log1p(freq * clonotypes)`` L2-normalised per row.
    """
    log_counts = np.log1p(freq * clonotypes[:, None])
    with np.errstate(invalid="ignore", divide="ignore"):
        return log_counts / np.linalg.norm(log_counts, axis=1, keepdims=True)


@dataclass(frozen=True)
class FeatureBlock:
    """Definition of a per-repertoire feature table backed by a ``tcrio`` dataset.

    Attributes:
        name: Block name passed to ``vf.load(..., features=...)``.
        kind: ``"technical"`` or ``"biological"``.
        description: Human-readable summary shown in ``vf.feature_blocks()``.
        read_table: Callable ``(Dataset) -> pl.DataFrame`` returning ``repertoire_id`` plus
            numeric feature columns.
        artifact: Optional ``tcrio`` artifact read by ``read_table``; ``None`` if no operation
            is required.
        profile: Optional transform ``(X, clonotypes) -> X_profile`` used by QC, PCA, and
            variance analysis (e.g., ``gene_usage_profile``).
    """

    name: str
    kind: str                                         # "technical" or "biological"
    description: str
    read_table: Callable[[Dataset], pl.DataFrame]     # repertoire_id + one column per feature
    artifact: Optional[Artifact] = None               # the tcrio result read; None = read_table alone
    profile: Optional[Callable[[np.ndarray, np.ndarray], np.ndarray]] = None  # what PCA and variance see

    @property
    def operation(self) -> Optional[type]:
        """The ``tcrio`` operation class producing ``artifact``, or ``None``."""
        return self.artifact.owner if self.artifact is not None else None

    def supports(self, locus: str) -> bool:
        """Return whether this feature block supports the given receptor locus (e.g. ``"TRB"``, ``"IGH"``)."""
        return self.operation is None or locus in self.operation.supported_loci

    def read(self, ds: Dataset, *, run_operations: bool = True) -> pl.DataFrame:
        """Read this block from a ``tcrio`` dataset, optionally running its operation if missing or stale.

        Args:
            ds: A ``tcrio`` ``Dataset`` already filtered to a single locus.
            run_operations: If ``True``, run the backing ``tcrio`` operation when missing or outdated.

        Returns:
            Polars DataFrame with column ``repertoire_id`` followed by ``Float64`` feature columns.
        """
        if not self.supports(ds.locus):
            raise ValueError(f"{self.name!r} comes from {self.operation.__name__}, which does not run on {ds.locus}")
        if self.operation is not None and run_operations:
            # tcrio reruns only a missing or stale result (e.g. after a version bump), and warns otherwise
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", message=".*already complete.*")
                ds.run_operation(self.operation())
        elif self.artifact is not None and not ds.get_result(self.artifact).exists():
            raise LookupError(f"{self.name!r} needs {self.operation.__name__}; run it, or pass run_operations=True")
        table = self.read_table(ds)
        return table.select("repertoire_id", pl.exclude("repertoire_id").cast(pl.Float64))


def _result(artifact: Artifact, transform: Callable[[pl.DataFrame], pl.DataFrame] = lambda t: t):
    return lambda ds: transform(ds.get_result(artifact).read())


# V genes whose usage varies between people for germline reasons, so their variation needn't be technical:
# deletion polymorphisms (Omer et al. 2022, Genome Med 14:2) and their linked alleles, confirmed as bimodal
# usage in three large cohorts (see the docs, "Germline variation"). tcrio stores the identical
# TRBV6-2 / TRBV6-3 pair as TRBV6-2.
GERMLINE_V_GENES = ("TRBV4-3", "TRBV6-2", "TRBV6-3", "TRBV7-2", "TRBV7-3", "TRBV28", "TRBV30")

RAREFACTION_DEPTHS =(20_000, 48_000, 200_000, 500_000)  # on tcrio's rarefaction grid


def _depth(ds: Dataset) -> pl.DataFrame:
    # Reads, and the expected unique clonotypes at fixed read depths: interpolated in log depth
    # between the rarefaction grid's points, extrapolated past a repertoire's own reads.
    curves = ds.get_result(ops.RarefactionReport.rarefaction_curves).read().sort("subsampling_depth")
    rows = []
    for (rep,), c in curves.group_by("repertoire_id"):
        clonotypes = np.interp(np.log(RAREFACTION_DEPTHS), np.log(c["subsampling_depth"]), c["expected_richness"])
        rows.append({"repertoire_id": rep, "reads": c["total_abundance"][0],
                     **{f"clonotypes at {d // 1000}k reads": n for d, n in zip(RAREFACTION_DEPTHS, clonotypes)}})
    return pl.DataFrame(rows)


FEATURE_BLOCKS: dict[str, FeatureBlock] = {b.name: b for b in (
    FeatureBlock("V genes", "technical", "share of clonotypes using each V gene",
                 _result(ops.GeneCountsSummary.v_counts), ops.GeneCountsSummary.v_counts, gene_usage_profile),
    FeatureBlock("J genes", "technical", "share of clonotypes using each J gene",
                 _result(ops.GeneCountsSummary.j_counts), ops.GeneCountsSummary.j_counts, gene_usage_profile),
    FeatureBlock("VJ bias", "technical", "log ratio of each V-J pairing to what independent V and J usage predicts",
                 _result(ops.GeneCountsSummary.vj_bias), ops.GeneCountsSummary.vj_bias),
    FeatureBlock("VDJ stats", "technical", "mean, sd, skew and kurtosis of trimming, P and N nucleotides",
                 _result(ops.VdjStatisticsSummary.summary, lambda t: t.select(pl.exclude("^.*_sum$"))),
                 ops.VdjStatisticsSummary.summary),
    FeatureBlock("depth", "technical", "reads, and expected unique clonotypes at 20k / 48k / 200k / 500k reads (rarefaction)",
                 _depth, ops.RarefactionReport.rarefaction_curves),
    # dichotomised at 0.5 so repertoire size does not leak in through the raw scores
    FeatureBlock("HLA", "biological", "inferred HLA carriage (score > 0.5)",
                 _result(ops.RepertoireHlaInference.inferred_hla,
                         lambda t: t.select("repertoire_id", (pl.exclude("repertoire_id") > 0.5).cast(pl.Float64))),
                 ops.RepertoireHlaInference.inferred_hla),
)}


def feature_blocks() -> pl.DataFrame:
    """List all registered feature blocks available for ``vf.load(..., features=...)``.

    Returns:
        Polars DataFrame with columns ``block``, ``kind`` (``"technical"`` or ``"biological"``),
        ``source`` (backing ``tcrio`` operation), and ``description``.
    """
    return pl.DataFrame([
        {"block": b.name, "kind": b.kind, "source": b.operation.__name__ if b.operation else "read_table",
         "description": b.description}
        for b in FEATURE_BLOCKS.values()
    ])
