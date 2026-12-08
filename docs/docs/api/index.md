# API reference

Quick map of the `vairrify` public API. Click a module in the sidebar or table below for full
signatures, parameters, and return schemas.

## Module overview

| Module | What it covers | Key entry points |
|---|---|---|
| [Repertoires & features](repertoires.md) | Loading a `tcrio` dataset, feature blocks, metadata edits, and QC | `vf.load`, `vf.feature_blocks`, `Repertoires`, `QCResult` |
| [Study design & analyses](design.md) | Variable roles, locked sample set, unsupervised & supervised confounder checks | `StudyDesign`, `BalanceResult`, `PCAResult`, `VarianceResult`, `BaselineResult`, `ShapResult` |
| [Plotting](plots.md) | Publication-ready figures for every audit step | `vf.plots.qc`, `balance`, `pca`, `pca_by_batch`, `variance`, `baseline`, `roc_pr`, `within_batch`, `shap`, `shap_beeswarm` |
| [Statistics (`stat_utils`)](stat_utils.md) | Lower-level statistical routines (PERMANOVA, PVCA, dispersion, Cramér's V) | `prepare_design`, `permanova`, `pvca`, `dispersion`, `variation_partitioning`, `cramers_v` |

## Data formats & conventions

- **Input dataset (`vf.load`):** A directory written by `tcrio`'s `DatasetIngester` containing
  standardised clonotype tables and patient/repertoire metadata.
- **Tables:** Every analysis step returns either a `polars.DataFrame` or a `Result` subclass whose
  `.table` attribute is a `polars.DataFrame` (displayed directly as a table in Jupyter notebooks).
- **Exports (`vf.save`):** Writes each result's `.table` as `<name>.tsv`, dropping list-typed columns.
- **Figures (`vf.plots.*`):** Every plotting function takes the corresponding step result and
  returns a `matplotlib.figure.Figure`.

## Results & export

::: vairrify.results.Result

::: vairrify.results.save
