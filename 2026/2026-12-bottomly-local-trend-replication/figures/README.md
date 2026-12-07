# Figure provenance

`bottomly-local-trend-replication.png` (1600 × 900 px) and its outlined vector companion `bottomly-local-trend-replication.svg` are rendered deterministically from the public tables in [../results/](../results/) using `render.py` and `lixfig.py`.

## Panel mapping

- **Left panel (`Experiment 4 (3 vs. 3) in held-out Exp 6 & 7`):** Draws `ho_d2_fdr10_pct` and `n_calls` from `../results/exp4_method_replication.csv` for `Shared (parametric and local)`, `DESeq2 parametric (default)`, `Lixiviant Bulk (NB GLM)`, `edgeR QL`, `Local-only extra`, and `Lixiviant Bulk (exact 3v3)` / `DESeq2 useT=TRUE`.
- **Right panel (`Leave-one-batch-out across all batches`):** Draws `pct_d2_fdr10` and `n_calls` from `../results/bottomly_lobo_replication.csv` for `shared_param_local` and `local_only_extra` across `Exp4_3v3_Lior`, `Exp4_3v4_all`, `Exp7_3v4_all`, and `Exp6_4v3_all`.

## Re-render

```sh
python render.py --results ../results
```

Set `LIXIVIANT_FONT_DIR` to a folder containing static `Inter` and `Source Serif 4` font files and pass `--strict-fonts` to reproduce exact typography.
