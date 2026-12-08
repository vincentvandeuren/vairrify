# vAIRRify

[![Documentation](https://img.shields.io/badge/docs-vincentvandeuren.github.io%2Fvairrify-2a78d6)](https://vincentvandeuren.github.io/vairrify/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

**Detecting technical and biological shortcuts in AIRR-seq machine learning.**

> **Documentation:** [https://vincentvandeuren.github.io/vairrify/](https://vincentvandeuren.github.io/vairrify/)
> — [Interactive workflow & notebooks](https://vincentvandeuren.github.io/vairrify/guide/overview/) ·
> [Installation](https://vincentvandeuren.github.io/vairrify/installation/) ·
> [Concepts](https://vincentvandeuren.github.io/vairrify/concepts/) ·
> [API reference](https://vincentvandeuren.github.io/vairrify/api/)

## Overview

Machine-learning models trained on adaptive immune receptor repertoires (AIRR-seq) can achieve high
accuracy by exploiting technical or biological confounders — such as sequencing batch, library
preparation, depth, or host genetics — rather than disease-specific biology (**shortcut learning**).

vAIRRify audits an AIRR-seq dataset (TCR or BCR) for such shortcuts before a model is trained or
while its results are evaluated:

1. **Prepare data & QC:** Ingest clonotype tables with `tcrio`, optionally check sample overlap /
   contamination, load repertoire feature blocks (`V genes`, `J genes`, `VJ bias`, `VDJ stats`,
   `depth`, `HLA`), and flag low-depth or atypical repertoires.
2. **Define study design:** Assign metadata roles (`label`, `batch`, `other_technical`,
   `covariates`, `controls`) and lock a single sample set.
3. **Confounder analysis:** Run unsupervised checks (batch–label balance, PCA & loadings, PVCA,
   PERMANOVA) and supervised checks (random-forest baseline classifier, within-batch evaluation,
   and SHAP feature attribution).

## Quickstart

```python
import vairrify as vf

reps = vf.load("data/processed/my_dataset", locus="TRB", features="V genes")
qc = reps.qc()
design = reps.design(
    label="disease",
    batch="study_name",
    covariates=["age", "sex"],
    exclude=qc.failed,
)

design.balance()                # batch–label confounding (Cramér's V)
design.pca()                    # batch vs. label clustering & loadings
design.variance()               # PVCA and PERMANOVA
base = design.baseline()        # out-of-fold random-forest baseline
design.within_batch(base)       # does performance hold within mixed-label batches?
design.shap(base)               # which features carry the signal?
```

See the [Installation guide](https://vincentvandeuren.github.io/vairrify/installation/) and
[Workflow & walkthrough notebooks](https://vincentvandeuren.github.io/vairrify/guide/overview/)
for end-to-end examples.

## Citation & manuscript reproducibility

If you use vAIRRify in your work, please cite:

> Stadelmaier J.\*, Van Deuren V.\*, Greiff V., Kowarik M., Mariotti-Ferrandiz E., Minervina A. A.,
> Nahnsen S., Pogorelyy M. V., Rawat P., Sandve G. K., Semerci A., Stervbo U., Thomas P. G.,
> Yaari G., Gabernet G.§, Meysman P.§ *Disentangling Biological from Confounding Signals in Disease
> Diagnostics from Adaptive Immune Receptor Repertoires.* (\* shared first authors, § shared senior
> authors)

Code to reproduce the figures and analyses in the manuscript is maintained in a separate repository:
[bmds-tue/airr_shortcut_learning](https://github.com/bmds-tue/airr_shortcut_learning).
