# Repertoires & features

Loading an ingested `tcrio` dataset, choosing feature blocks, inspecting/cleaning metadata, and
running repertoire quality control (Stage 1).

`vf.load` is an alias for `Repertoires.load`. Built-in blocks are registered in `vf.FEATURE_BLOCKS`.

## Repertoires

::: vairrify.repertoires.Repertoires
    options:
      members:
        - load
        - overview
        - with_metadata
        - qc
        - design
        - ids
        - present
        - profile
        - weights

## Quality control

::: vairrify.qc.QCResult
    options:
      members:
        - failed
        - atypical
        - flagged

## Feature blocks

::: vairrify.features.feature_blocks

::: vairrify.features.FeatureBlock

::: vairrify.features.gene_usage_profile
