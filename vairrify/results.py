"""What the steps return: a main table, plus whatever the plots need."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import polars as pl


@dataclass(frozen=True)
class Result:
    """Base container returned by audit steps.

    Displays as ``table`` in Jupyter notebooks; subclasses attach extra arrays and metadata
    consumed by ``vairrify.plots``.

    Attributes:
        table: Primary Polars DataFrame summary of the step.
    """

    table: pl.DataFrame

    def __repr__(self) -> str:
        return repr(self.table)

    def _repr_html_(self) -> str:
        return self.table._repr_html_()


def save(out_dir: str | Path, **results: Result | pl.DataFrame) -> list[Path]:
    """Export one or more step results or Polars DataFrames as TSV files.

    List-typed columns are dropped before writing so every output is a flat tab-separated table
    named ``<keyword>.tsv`` inside ``out_dir``.

    Args:
        out_dir: Destination directory (created if it does not exist).
        **results: Keyword arguments mapping output stems to a ``Result`` or ``pl.DataFrame``,
            e.g. ``vf.save("results/", qc=qc, variance=var, baseline=base)``.

    Returns:
        List of paths written.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    written = []
    for name, result in results.items():
        table = result.table if isinstance(result, Result) else result
        path = out_dir / f"{name}.tsv"
        table.drop(pl.selectors.by_dtype(pl.List)).write_csv(path, separator="\t")
        written.append(path)
    return written
