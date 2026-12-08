# vAIRRify

Machine-learning models trained on adaptive immune receptor repertoires (AIRR-seq) can reach high
accuracy by recognising technical variation, such as the sequencing batch, depth or library
preparation, instead of the biology they are meant to learn: **shortcut learning**.

vAIRRify audits an AIRR-seq dataset for technical and biological shortcuts — before a model is trained or while its results are evaluated. It works across receptor loci (e.g., TCR and BCR), arbitrary phenotype or disease labels, and multi-study or multi-batch designs.

![Biological and technical factors shaping an observed immune receptor repertoire](img/bias_figure.svg)

## What it checks

| Question | Analysis |
|---|---|
| Are the label and the (sequencing) batch tied together? | Repertoires per batch and label, Cramér's V, mixed- vs. single-label batches |
| What drives variation in the repertoire properties? | PCA, PVCA, PERMANOVA |
| Can simple repertoire properties predict the label? | Random-forest baseline classifier |
| Which features carry it? | SHAP feature attribution |
| Does that signal hold once the batch is fixed? | Within-batch evaluation |

## Install

```bash
pip install vairrify          # TODO: once on PyPI; until then see Installation
```

## Quickstart

```python
import vairrify as vf

reps = vf.load("data/processed/my_dataset", locus="TRB", features="V genes")
qc = reps.qc()
design = reps.design(label="disease", batch="study_name", covariates=["age", "sex"], exclude=qc.failed)

design.variance()                    # what drives V-gene usage
base = design.baseline()             # can V-gene usage predict the label?
design.within_batch(base)            # ... also within mixed-label batches?
```

## Where next

- [Installation](installation.md): requirements and setup
- [Workflow & getting started](guide/overview.md): interactive audit flowchart and walkthrough notebooks
- [Concepts](concepts.md): shortcut learning, variable roles, feature blocks, and sample handling
- [API reference](api/index.md): full function signatures, parameters, return types, and data formats
- [Limitations](limitations.md): methodological caveats

## Citation & reproducibility

If you use vAIRRify in your work, please cite:

Stadelmaier J.\*, Van Deuren V.\*, Greiff V., Kowarik M., Mariotti-Ferrandiz E., Minervina A. A.,
Nahnsen S., Pogorelyy M. V., Rawat P., Sandve G. K., Semerci A., Stervbo U., Thomas P. G., Yaari G.,
Gabernet G.§, Meysman P.§ *Disentangling Biological from Confounding Signals in Disease Diagnostics
from Adaptive Immune Receptor Repertoires.*
(\* shared first authors, § shared senior authors)

Code to reproduce the figures and analyses in the manuscript is maintained in a separate repository:
[bmds-tue/airr_shortcut_learning](https://github.com/bmds-tue/airr_shortcut_learning).

vAIRRify is MIT-licensed.
