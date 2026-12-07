# Reproducing the Bottomly baseline and cross-batch replication

Reproduces Lior Pachter's Experiment 4 (`3 vs. 3`) `DESeq2` `parametric` vs. `local` comparison (`427` vs. `822` calls at `FDR < 0.10`), evaluates cross-batch replication in the 14 held-out mice from Experiments 6 & 7 using `DESeq2`, `edgeR` QL, and a distribution-free `1,225`-assignment exact within-batch permutation test, runs leave-one-batch-out across all three Bottomly batches, exports the 20 random `3 vs. 3` C57BL/6J null splits (`set.seed(12)`), and records scaling from `df = 4` to `df = 17`.

## Environment

Pinned session details are recorded in [sessionInfo.txt](sessionInfo.txt):

- R `4.6.1`
- `DESeq2` `1.52.0`
- `edgeR` `4.10.7`
- `limma` `3.68.5`
- `locfit` `1.5-9.12`

## Run

First download `bottomly_count_table.txt` and `bottomly_phenodata.txt` into `raw/` (see [../DATA_PROVENANCE.md](../DATA_PROVENANCE.md)), then run:

```sh
Rscript baseline/reproduce_bottomly_replication.R raw out
```

This writes `exp4_r_baseline_replication.csv`, `exp4_vs_heldout.csv`, `bottomly_lobo_replication.csv`, `bottomly_df_scaling.csv`, `heldout_14_exact_perm.csv`, `lior_20_null_splits.csv`, and `sessionInfo.txt` into `out/`, plus `bottomly_exp4_3v3_counts.tsv` and `bottomly_exp4_3v3_metadata.tsv` ready for [../lixiviant_request.json](../lixiviant_request.json).
