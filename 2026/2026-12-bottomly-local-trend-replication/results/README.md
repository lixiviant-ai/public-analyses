# Public results tables

Every value quoted in the note and drawn in the figure comes from the tables below.

## `exp4_method_replication.csv`

Experiment 4 (`3 vs. 3`, `10,581` genes with `rowSums >= 10`) call sets evaluated in the 14 held-out mice from Experiments 6 & 7 (`11,540` genes with `rowSums >= 10`, design `~ experiment + strain`, `df = 11`).

- `method_or_group`: Discovery call set or partition on Experiment 4 (`FDR < 0.10`, or `padj_BH <= 0.10` in Lixiviant Bulk).
- `n_calls`: Number of called genes in Experiment 4.
- `ho_same_sign_n`, `ho_same_sign_pct`: Count and percentage matching sign in held-out DESeq2 parametric (`~ experiment + strain`).
- `ho_d2_p05_n`, `ho_d2_p05_pct`: Count and percentage with matching sign and held-out DESeq2 raw `p < 0.05`.
- `ho_d2_fdr10_n`, `ho_d2_fdr10_pct`: Count and percentage with matching sign and held-out DESeq2 `padj < 0.10`.
- `ho_edger_fdr10_n`, `ho_edger_fdr10_pct`: Count and percentage with matching sign and held-out `edgeR` QL `padj < 0.10`.
- `ho_lix_fdr10_n`, `ho_lix_fdr10_pct`: Count and percentage with matching sign and held-out Lixiviant Bulk (NB GLM) `padj_BH <= 0.10`.
- `ho_perm_p05_n`, `ho_perm_p05_pct`: Count and percentage with matching sign and exact within-batch stratified permutation `p < 0.05` across all `1,225` label assignments in Experiments 6 & 7 (no NB model).
- `ho_perm_bh10_n`, `ho_perm_bh10_pct`: Count and percentage with matching sign and exact within-batch stratified permutation `BH < 0.10`.
- `ho_opp_d2_p05_n`: Count of genes reversing sign in held-out DESeq2 with `p < 0.05`.
- `exact_3v3_min_p_hits`, `exact_3v3_min_p_pct`: Count and percentage achieving the smallest possible two-sided `3 vs. 3` exact permutation `p = 1/10` (`2/20` assignments) in Experiment 4.

## `bottomly_lobo_replication.csv`

Three-fold leave-one-batch-out replication across Bottomly Experiments 4, 6, and 7 (plus Lior Pachter's `3 vs. 3` Experiment 4 subset).

- `fold`: Discovery batch (`Exp4_3v3_Lior`, `Exp4_3v4_all`, `Exp6_4v3_all`, `Exp7_3v4_all`).
- `n_disc_samples`, `df_disc`, `n_ho_samples`, `n_genes`: Discovery sample count, residual degrees of freedom, held-out sample count across the other two batches, and retained discovery genes (`rowSums >= 10`).
- `trend_param`, `trend_local`, `trend_ratio`: Median fitted dispersion trend under `fitType = "parametric"` and `fitType = "local"` and their ratio.
- `set`: Call set (`DESeq2_parametric`, `DESeq2_local`, `shared_param_local`, `local_only_extra`, `edgeR_QL`).
- `n_calls`, `pct_same_sign`, `pct_p05_same`, `pct_d2_fdr10`, `pct_ql_fdr10`, `ho_opp_p05`: Discovery count and replication percentages in the other two held-out batches (`~ experiment + strain`).

## `bottomly_df_scaling.csv`

Dispersion-trend gap, call counts, `useT = TRUE` collapse, and exact permutation resolution across residual degrees of freedom (`df = 4`, `11`, `17`) on the same C57BL/6J vs. DBA/2J biological contrast.

- `empirical_ratio`: Observed `median(dispFit_local) / median(dispFit_parametric)`.
- `theoretical_bias`: Exact $\exp(\psi(\text{df}/2) - \log(\text{df}/2))$ log-chi-square expectation from Pachter (2026).
- `local_pct_increase`: Percentage increase in calls when switching `fitType = "parametric"` to `fitType = "local"` at `FDR < 0.10`.
- `exact_within_batch_assignments`: Total exact within-batch label assignments ($\binom{6}{3}=20$, $\binom{7}{3}\binom{7}{4}=1,225$, $\binom{7}{3}\binom{7}{4}\binom{7}{3}=42,875$).

## `concrete_genes.csv`

Eleven named mouse striatum genes illustrating three behaviors among Experiment 4 calls: five active `local`-only protein-coding calls that reverse sign at held-out `FDR < 0.05` (`Vgf`, `Irs2`, `Npas4`, `Per2`, `Zic1`), three `local`-only calls that are flat null (`p > 0.5`) in held-out mice (`Nedd8`, `Itih5`, `Vwa1`), and three shared positive controls including textbook B6/D2 polymorphisms (`Alad`, `Cox7a2l`, `Scg5`). Columns report Experiment 4 DESeq2 `parametric`/`local` adjusted P and final dispersions, Lixiviant Bulk NB GLM `padj_BH` and exact `3 vs. 3` randomization `p`, held-out DESeq2 and exact `1,225`-permutation P values, and per-batch normalized `log2(D2 / B6)` ratios across Experiments 4, 6, and 7.

## `lixiviant_20_null_splits_summary.csv`

Per-split Lixiviant Bulk (`expression.complete.bulk`, v3) results across the exact 20 random `3 vs. 3` null splits of Bottomly's 10 C57BL/6J mice (`set.seed(12)`, `~ condition`, matching Pachter's `a6_local_trend.R`).

- `split`: Split index (`1` to `20`).
- `tested`: Number of genes tested (`min_gene_count = 1`, requiring non-zero counts in at least 3 of 6 mice on the `rowSums >= 10` matrix).
- `glm_DE`: Model-conditional NB GLM discoveries at `BH < 0.10`.
- `exact_DE`: Exact group-randomization discoveries at `BH < 0.10` (`0` across all 20 splits).
- `exact_min_p`: Smallest achievable two-sided exact permutation P value (`0.10` for every `3 vs. 3` split).
- `glm_p01`: Fraction of tested genes with NB GLM raw `p < 0.01`.
