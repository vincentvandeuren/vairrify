# Concepts

## Shortcut learning in AIRR-seq

An observed adaptive immune receptor repertoire is shaped not only by the disease or phenotype of
interest, but also by technical and biological factors. When those factors align with the prediction
label, a machine-learning model can reach high accuracy by recognising the confounder instead of
disease-specific biology — **shortcut learning** — and fail to generalise to independent cohorts or
clinical settings.

- **Technical confounders** shape which receptors are observed and at what abundance: primer
  hybridisation and amplification efficiency (which distort V/J-gene usage and clone frequencies),
  RNA vs. DNA protocol and transcript stability, recovered cell input and sequencing depth (which
  affect clonal abundance, diversity, and detection of rare V genes), and sample preparation or
  sequencing run effects.
- **Biological confounders** can also align with labels across cohorts: host genetics such as HLA
  genotype (for diseases with HLA-associated risk), demographics (age, sex, ancestry), cell-subset
  composition, and uneven geographic exposure histories (e.g. CMV or HIV prevalence coupled with
  population HLA frequencies).

Shortcuts in AIRR-seq are harder to spot than in many other domains because general repertoire
properties (such as V-gene usage) can be shaped simultaneously by confounding and by true disease
biology, while the disease-specific receptors that would serve as ground truth are usually unknown.

## Variable roles

Every metadata column passed to `reps.design(...)` is assigned one role:

| Role | What it is | Examples |
|---|---|---|
| `label` | Target a downstream model would predict (categorical) | `disease`, `serostatus` |
| `batch` | Main technical grouping | `study`, `sequencing_run`, `library_prep` |
| `other_technical` | Additional technical factors | `experiment`, `log10_clonotypes` |
| `covariates` | Biological factors that may shape the repertoire | `age`, `sex`, `ancestry` |
| `controls` | Negative controls that should explain no variation | `cv_fold`, `random_control` |

- A variable's type (continuous vs. categorical) is inferred from its column dtype; cast numeric IDs
  to strings with `reps.with_metadata(...)` if they should be treated as categorical.
- Each `StudyDesign` audits one `label`; to audit a second label, create a second design.

## Feature blocks

A **feature block** is a per-repertoire feature table computed from a `tcrio` dataset. Call
`vf.feature_blocks()` to list all available blocks:

| Block | Kind | Source (`tcrio`) | Features |
|---|---|---|---|
| `V genes` | technical | `GeneCountsSummary` | Share of clonotypes using each V gene |
| `J genes` | technical | `GeneCountsSummary` | Share of clonotypes using each J gene |
| `VJ bias` | technical | `GeneCountsSummary` | Log ratio of each V–J pairing to independent V and J usage |
| `VDJ stats` | technical | `VdjStatisticsSummary` | Mean, SD, skew, and kurtosis of trimming, P, and N nucleotides |
| `depth` | technical | `RarefactionReport` | Reads and expected clonotypes at 20k / 48k / 200k / 500k reads |
| `HLA` | biological | `RepertoireHlaInference` | Inferred HLA allele carriage (`score > 0.5`) |

Key conventions:

- **One feature selection per audit:** `vf.load(..., features=...)` loads either a single block or
  several blocks side by side; QC, PCA, variance analysis, and the baseline classifier all operate on
  that selection.
- **Equal block weighting:** When multiple blocks are combined, each block's standardised features
  are weighted by $1 / \sqrt{k}$ (where $k$ is the number of non-constant features in that block) so
  every block contributes equal total variance to QC, PCA, and variance analysis regardless of its
  size.
- **Gene-usage profile (`V genes`, `J genes`):** For QC, PCA, and variance analysis, gene counts are
  `log1p`-transformed and L2-normalised per repertoire. Identical genes (`TRBV6-2` and `TRBV6-3`) are
  reported together as `TRBV6-2`. Known germline-variable V genes are highlighted in PCA loadings
  (see [Germline variation](germline.md)).
- **Depth vs. repertoire size:** Total unique clonotype count is not a standalone 1-feature block
  (a single high-variance feature can dominate a joint PCA axis). Use the `depth` block for
  rarefaction-based depth features, or include `log10_clonotypes` via
  `other_technical=["log10_clonotypes"]`.
- **HLA inference:** Inferred HLA scores are dichotomised at `0.5` so repertoire size does not leak
  into the scores. HLA inference is currently TRB-only.

## Sample handling & repeated measures

- **Locked sample set:** `reps.design(...)` keeps repertoires that have complete feature values, a
  non-missing `label` and `batch`, and are not listed in `exclude` (typically `qc.failed`). Every
  downstream analysis runs on this locked sample set (`design.samples()` reports exact counts).
- **Repeated measures:** All repertoires from a patient are retained. The baseline classifier's
  random cross-validation splits keep all repertoires from the same patient in the same fold to
  prevent patient-level leakage; PERMANOVA permutations currently treat repertoires as independent.
- **Missing covariates and rare levels:** Continuous covariates with missing values are dropped for
  PCA and variance analysis. Categorical covariate/control missing values are controlled by
  `covariate_missing` (`"level"` creates an `"unknown"` group; `"drop"` removes the rows), and
  levels smaller than `min_level_size` are merged into `"other"`.
