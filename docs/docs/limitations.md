# Limitations

- **Repeated measures:** All repertoires from a patient are retained. The baseline classifier's
  random cross-validation folds keep a patient's repertoires together, but PERMANOVA permutations
  treat repertoires as independent.
- **Labels:** Each `StudyDesign` audits one categorical label. Multi-class labels are evaluated
  one-versus-rest; continuous labels are not supported directly (bin them with
  `reps.with_metadata(...)`).
- **Mixed-label batches:** Within-batch evaluation requires batches that contain both a class and
  the rest (at least `min_group_class_size` of each). Merged datasets with single-label studies often
  have few such batches.
- **Extrapolated depth:** Expected clonotype counts at sequencing depths above a repertoire's own
  read count come from `tcrio`'s rarefaction extrapolation rather than direct measurement.
- **Loci:** HLA inference (`HLA` block) is currently TRB-only; gene-usage and VDJ feature blocks
  support the loci available in `tcrio` (e.g., TRB, IGH).
- **Inferred HLA scores:** HLA carriage is inferred from the repertoire by an external model and may
  itself reflect dataset-specific biases or other repertoire properties besides HLA genotype.
- **Technical vs. biological interpretation:** Treating broad repertoire differences (such as
  V-gene usage) as technical is an assumption — they can also carry genuine disease signal (for
  example, disease-associated V-gene expansions) or biological bystander effects (such as
  HLA-associated risk alleles, which should still predict within batches). Some V genes also vary
  for germline reasons (see [Germline variation](germline.md)).
- **Protocol differences:** DNA- and RNA-based protocols sample different underlying molecules, so
  differences or poor transfer between them can reflect biological as well as technical variation,
  and independent cohorts may differ in depth or clinical severity.
