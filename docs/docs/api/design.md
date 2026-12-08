# Study design & analyses

Locking variable roles and samples (Stage 2) and running unsupervised and supervised confounder
analyses (Stage 3).

## StudyDesign

::: vairrify.design.StudyDesign
    options:
      members:
        - summary
        - samples
        - variables
        - balance
        - pca
        - variance
        - baseline
        - within_batch
        - shap

## Unsupervised result objects

::: vairrify.design.BalanceResult

::: vairrify.variance.PCAResult
    options:
      members:
        - block_shares

::: vairrify.variance.VarianceResult

## Supervised result objects & defaults

::: vairrify.baseline.BaselineResult

::: vairrify.baseline.Fit

::: vairrify.baseline.ShapResult

::: vairrify.baseline.default_forest
