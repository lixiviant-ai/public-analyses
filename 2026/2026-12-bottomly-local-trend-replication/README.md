# Do DESeq2's extra local-trend calls replicate across batches?

In [*Bugs and not bugs in DESeq2 and edgeR*](https://liorpachter.wordpress.com/2026/12/06/bugs-and-not-bugs-in-deseq2-and-edger/) (6 December 2026), Lior Pachter analyzed how small-sample (`3 vs. 3`) bulk RNA-seq calls depend on dispersion-trend fitting and test calibration. Using Experiment 4 of Bottomly et al. (*PLOS ONE*, 2011; C57BL/6J vs. DBA/2J mouse striatum, `3 vs. 3`, `10,581` genes with `rowSums >= 10`), he showed that `DESeq2` with `fitType = "local"` estimates a 31% lower median dispersion trend than `fitType = "parametric"` (`0.0309` vs. `0.0446`) and calls **822** genes at `FDR < 0.10` versus **427** for `parametric`, noting: *"Without truth labels we cannot say how many of the extra calls are false; the simulation (Analysis 1) shows that the local fit is anti-conservative in this setting."*

Because Bottomly et al. (2011) sequenced **14 additional independent mice across two separate batches** (Experiments 6 and 7: 7 C57BL/6J vs. 7 DBA/2J), we tested every Experiment 4 call set in those held-out batches using three negative-binomial fits (`DESeq2 parametric`, `edgeR` QL, Lixiviant Bulk) and a **100% distribution-free exact within-batch stratified permutation test** across all $\binom{7}{3}\binom{7}{4} = 1,225$ label assignments. Among the **407 extra calls** added only by `fitType = "local"` (`415` shared, `12` parametric-only), **41.5%** (`169/407`) replicate in the same direction at `FDR < 0.10` in held-out `DESeq2`, `edgeR` QL, and Lixiviant Bulk (**36.4%**, `148/407`, under exact distribution-free permutation `BH < 0.10`), compared with **75.4%** (`313/415`; **67.7%** exact permutation) for calls shared by both trends. The same roughly two-fold drop holds in **leave-one-batch-out across all three Bottomly batches**.

![Two-panel horizontal comparison of cross-batch replication in Bottomly et al. mouse striatum RNA-seq. Left: among Experiment 4 (3 vs. 3) calls tested in 14 held-out mice from Experiments 6 and 7 at FDR < 0.10 with matching direction, 75.4% of shared DESeq2 parametric-and-local calls (313 of 415), 74.7% of DESeq2 parametric calls (319 of 427), 74.0% of Lixiviant Bulk NB GLM calls (310 of 419), and 70.5% of edgeR QL calls (332 of 471) replicate, compared with 41.5% of the 407 local-only extra calls (169 of 407); both exact 3-versus-3 randomization (minimum raw p = 0.10) and DESeq2 useT=TRUE make 0 calls. Right: leave-one-batch-out dumbbell plot across all four discovery folds shows local-only extra calls replicate at roughly half the shared rate in every batch: Experiment 4 3v3 (75.4% to 41.5%), Experiment 4 full 3v4 (71.7% to 45.4%), Experiment 7 full 3v4 (76.5% to 38.1%), and Experiment 6 full 4v3 (38.9% to 19.0%).](figures/bottomly-local-trend-replication.png)

| Detail | Record |
| --- | --- |
| Dataset | Bottomly et al., *PLOS ONE* 6(3):e17820 (2011, CC BY), SRA `SRP004777` via ReCount v1 (`36,536` genes × `21` mice across Experiments 4, 6, and 7) |
| Original analysis | Pachter (2026), `a6_local_trend.R`: Experiment 4 (`3 vs. 3`, `10,581` genes with `rowSums >= 10`), `DESeq2` `~ strain`, `fitType = "parametric"` (`427` calls) vs. `fitType = "local"` (`822` calls) at `FDR < 0.10` |
| Additional check | Cross-batch replication in 14 held-out mice (`Experiments 6 & 7`, `~ experiment + strain`, `11,540` genes) using `DESeq2`, `edgeR` QL, Lixiviant `expression.complete.bulk` (v3, model-conditional NB GLM + exact randomization), and exact `1,225`-assignment within-batch permutation; 3-fold leave-one-batch-out; residual-df scaling (`df = 4`, `11`, `17`) |
| Outcome | `local`-only calls (`407`) replicate at `41.5%` (DESeq2/edgeR/Lixiviant Bulk `FDR < 0.10`) and `36.4%` (`1,225`-perm `BH < 0.10`), vs. `75.4%` / `67.7%` for shared calls (`415`); `50.9%` (`207/407`) fail nominal exact `p < 0.05` same-sign replication; `DESeq2 useT = TRUE` and exact `3 vs. 3` randomization both return `0` calls |
| Relevant modules | Expression |

## Comparison

### 1. Experiment 4 (`3 vs. 3`) calls tested in 14 held-out mice

We first reproduced Pachter's exact Experiment 4 (`3 vs. 3`) comparison in R `4.6.1` (`DESeq2 1.52.0`, `edgeR 4.10.7`), matching `427` `parametric` and `822` `local` calls (`415` shared, `12` parametric-only, `407` local-only; median fitted trend `0.0446` vs. `0.0309`, `0.69×`). We then evaluated each Experiment 4 call set on the 14 independent mice in Experiments 6 and 7 (`~ experiment + strain`, `df = 11`, `11,540` genes with `rowSums >= 10`), requiring matching log₂ fold-change direction. Full counts and denominators are in [exp4_method_replication.csv](results/exp4_method_replication.csv) and [summary_table.csv](summary_table.csv).

| Experiment 4 (`3 vs. 3`) call set | Exp 4 calls | Held-out DESeq2 `FDR < 0.10` | Held-out `edgeR` QL `FDR < 0.10` | Held-out Lixiviant Bulk `FDR <= 0.10` | Held-out exact perm (`1,225`) `BH < 0.10` | Held-out exact perm `p < 0.05` (same sign) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| **Shared (`parametric ∩ local`)** | **415** | **75.4%** (`313`) | **74.0%** (`307`) | **75.4%** (`313`) | **67.7%** (`281`) | **79.3%** (`329`) |
| **`Local`-only extra** | **407** | **41.5%** (`169`) | **41.5%** (`169`) | **41.5%** (`169`) | **36.4%** (`148`) | **49.1%** (`200`) |
| `Parametric`-only | 12 | 50.0% (`6`) | 50.0% (`6`) | 41.7% (`5`) | 50.0% (`6`) | 58.3% (`7`) |
| `DESeq2 parametric` (default) | 427 | 74.7% (`319`) | 73.3% (`313`) | 74.5% (`318`) | 67.2% (`287`) | 78.7% (`336`) |
| Lixiviant Bulk (NB GLM) | 419 | 74.0% (`310`) | 72.6% (`304`) | 74.0% (`310`) | 66.1% (`277`) | 77.3% (`324`) |
| `edgeR` QL (same `10,581` genes) | 471 | 70.5% (`332`) | 70.3% (`331`) | 70.1% (`330`) | 63.9% (`301`) | 74.7% (`352`) |
| `DESeq2 local` (default) | 822 | 58.6% (`482`) | 57.9% (`476`) | 58.6% (`482`) | 52.2% (`429`) | 64.4% (`529`) |
| `DESeq2 useT = TRUE` (param / local) | **0** | — | — | — | — | — |
| Lixiviant Bulk (exact `3 vs. 3` randomization) | **0** | — | — | — | — | — |

The extra `407` `local`-only calls are neither pure noise nor equivalent to the `parametric` shortlist:

- **Roughly half fail even nominal replication:** `207 / 407` (`50.9%`) do not reach nominal `p < 0.05` in the same direction under the distribution-free `1,225`-assignment held-out permutation test (`195 / 407 = 47.9%` under held-out DESeq2). Fifty-five sit flatly near null (`held-out DESeq2 p > 0.5`), such as *Nedd8* (`ENSMUSG00000010376`, Exp 4 `parametric` `padj = 0.128` → `local` `0.0117`; held-out `p = 0.676`, exact perm `p = 0.776`) and *Itih5* (`ENSMUSG00000025780`, `0.119` → `0.0128`; held-out `p = 0.802`, exact perm `p = 0.765`).
- **Six reverse sign at held-out `FDR < 0.05` (`4 / 407` vs. `0 / 415` shared calls at exact-permutation `BH < 0.05`):** Specifically *Vgf* (`ENSMUSG00000037428`, Exp 4 `local` `LFC = −0.38`, `padj = 0.0182` vs. held-out `LFC = +0.48`, `padj = 4.48 × 10⁻⁶`, exact perm `p = 1/1225`, `BH = 0.0186`), *Irs2* (`−0.42` → `+0.59`, `padj = 2.24 × 10⁻⁶`, exact perm `BH = 0.0186`), *Per2* (`−0.37` → `+0.29`, `padj = 7.54 × 10⁻⁴`, exact perm `BH = 0.0272`), *Npas4* (`−0.60` → `+0.61`, `padj = 7.57 × 10⁻³`), *Zic1* (`−0.58` → `+0.60`, `padj = 0.033`), and retired NCBIM37 model `ENSMUSG00000073082` (`−0.63` → `+0.43`, `padj = 0.024`, exact perm `BH = 0.0186`), compared with `3 / 415` (`0.7%`) shared calls at held-out DESeq2 `FDR < 0.05` and `0 / 415` at exact-permutation `BH < 0.05`. *Vgf*, *Npas4*, *Irs2*, and *Per2* are circadian or activity-regulated striatal genes whose single-batch fluctuations get promoted once `local` pulls their dispersion down by ~30–40%. Per-batch trajectories across Experiments 4, 6, and 7 are tabulated in [concrete_genes.csv](results/concrete_genes.csv).
- **Yet `36–42%` are real replicated strain differences:** `169 / 407` replicate at held-out `FDR < 0.10` in all three NB models (`148 / 407` under exact distribution-free permutation `BH < 0.10`), and `88.5%` (`360/407`) match sign in held-out mice (vs. `64.6%` among the `9,747` genes called by neither). Consistent with Pachter's simulation finding that `useT = TRUE` over-corrects by ignoring prior degrees of freedom, enabling `useT = TRUE` on real counts drops Experiment 4 discoveries to **0 / 10,581** (eliminating textbook B6/D2 polymorphisms such as *Alad* and *Cox7a2l*) and likewise drops Himes et al. `airway` (`4 vs. 4` paired, `df = 3`, `16,139` expressed genes) to **0 / 16,139** (eliminating *CRISPLD2*).

### 2. Three-fold leave-one-batch-out across all Bottomly batches

To verify that Experiment 4 is not a fluke, we repeated the identical check leaving out each of Bottomly's three independent sequencing batches in turn ([bottomly_lobo_replication.csv](results/bottomly_lobo_replication.csv)):

| Discovery fold | Residual df | `local / param` trend | Shared (`param ∩ local`) held-out `FDR < 0.10` | `Local`-only extra calls | `Local`-only held-out `FDR < 0.10` |
| --- | ---: | ---: | ---: | ---: | ---: |
| Exp 4 (`3 vs. 3`, Pachter) → Exp 6+7 | 4 | 0.69× | **75.4%** (`313/415`) | +407 | **41.5%** (`169/407`) |
| Exp 4 (`3 vs. 4`, full batch) → Exp 6+7 | 5 | 0.68× | **71.7%** (`319/445`) | +295 | **45.4%** (`134/295`) |
| Exp 7 (`3 vs. 4`, full batch) → Exp 4+6 | 5 | 0.70× | **76.5%** (`452/591`) | +352 | **38.1%** (`134/352`) |
| Exp 6 (`4 vs. 3`, full batch) → Exp 4+7 | 5 | 0.72× | **38.9%** (`488/1,254`) | +436 | **19.0%** (`83/436`) |

In every batch, `fitType = "local"` pulls the dispersion trend down to `0.68–0.72×`, adds `295–436` extra calls, and cuts the held-out replication rate of those extra calls roughly in half. Experiment 6 also illustrates a complementary lesson: even `DESeq2 parametric` (`38.9%`) and `edgeR` QL (`36.6%`) replicate poorly out of Experiment 6 alone, showing that batch-specific variation inside a single `3 vs. 4` experiment cannot be diagnosed by swapping parametric NB models alone.

### 3. Why the trend gap persists at higher `df` even as call inflation shrinks

Pachter derived the exact downward bias of fitting `locfit` on log dispersions under constant true dispersion as $\exp(\psi(\text{df}/2) - \log(\text{df}/2))$, which predicts `0.763` at `df = 4` and approaches `1` at larger `df` (`0.911` at `df = 11`, `0.942` at `df = 17`). On real Bottomly data ([bottomly_df_scaling.csv](results/bottomly_df_scaling.csv)), however, the empirical `local / parametric` median trend ratio stays near `0.71×` even at `df = 17`:

| Bottomly cohort | Residual df | Empirical `local / param` trend | Theoretical $\chi^2_{\text{df}}$ factor | `DESeq2 param` | `DESeq2 local` (Δ%) | `DESeq2 useT` | `edgeR` QL | Lixiviant Bulk (NB GLM) | Exact within-batch assignments |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Exp 4 (`3 vs. 3`) | 4 | **0.692** | 0.763 | 427 | 822 (**+92.5%**) | 0 | 471 | 419 | 20 (`0` exact BH calls) |
| Exp 6+7 (`14` mice) | 11 | **0.708** | 0.911 | 1,973 | 2,265 (**+14.8%**) | 1,064 | 1,998 | 1,955 | 1,225 (`1,732` exact BH calls) |
| All `21` mice | 17 | **0.715** | 0.942 | 2,511 | 2,770 (**+10.3%**) | 1,929 | 2,584 | 2,499 | 42,875 |

Because real transcriptomes have genuine gene-to-gene dispersion heterogeneity within each abundance bin, fitting on the log scale targets the geometric mean rather than the Gamma GLM's arithmetic mean, keeping the trend ratio near `0.71×` by Jensen's inequality even as finite-df $\chi^2$ sampling noise shrinks at `df = 17`. Even so, increasing biological replication cuts the `local` call-count distortion nearly ninefold (`+92.5%` → `+10.3%`) as per-gene likelihoods outweigh the trend prior, brings `DESeq2 parametric`, `edgeR` QL, and Lixiviant Bulk within ~3% of each other, and unlocks exact distribution-free inference (`1,732` BH calls at `df = 11`).

### 4. Separating model-conditional calls from finite-sample randomization in the output

Pachter observed in his introduction that where packages make different statistical or implementation choices, the resulting calibration differences are *"invisible from the output."* Running Lixiviant's [`expression.complete.bulk`](https://lixiviant.ai/docs/modules/expression/) workflow (v3, [lixiviant_request.json](lixiviant_request.json)) on the identical Experiment 4 (`3 vs. 3`) counts makes parametric dependence explicit by reporting two columns side by side for the `10,575` tested genes (those with non-zero counts in at least 3 of the 6 mice):

- **Model-conditional NB GLM (`padj_BH`):** `419` calls (`408 / 421` shared with no-filter `DESeq2 parametric`, `74.0%` held-out replication), explicitly scoped to the fitted negative-binomial dispersion model.
- **Exact finite-sample group randomization (`exact_perm_p_value`, `exact_perm_padj_BH`):** `0` BH discoveries across `10,575` tested genes, with smallest achievable two-sided raw `p = 1/10` (`2 / 20` assignments over $\binom{6}{3} = 20$) and smallest achievable `BH = 0.4338`. Within Experiment 4 itself, `48 / 407` (`11.8%`) of `local`-only calls do not even attain the minimal `p = 1/10` group separation on the six mice (exact `p = 0.20` or `0.30`), compared with `8 / 415` (`1.9%`) of shared calls.

Across Pachter's 20 real-data `3 vs. 3` null splits of the 10 C57BL/6J mice (`set.seed(12)`, unadjusted `~ condition`, [lixiviant_20_null_splits_summary.csv](results/lixiviant_20_null_splits_summary.csv)), Lixiviant Bulk's parametric NB GLM behaves like other NB Wald fits—averaging **7.35** calls (median `0.5`, `10/20` splits `> 0`, `mean(p < 0.01) = 0.0070`, dominated by `121` calls on the batch-unbalanced Split 12; compared with Pachter's `a6.log` averages of `11.45` for `DESeq2 parametric`, `82.40` for `DESeq2 local`, and `0.05` for `edgeR` QL without batch, or Pachter's Table 11 averages of `28.4`, `61.7`, and `48.4` once `~ batch + g` leaves only `df = 2`)—while **exact group randomization returns `0` calls on all `20 / 20` splits (`min exact p = 0.10`)** right beside it. Because no `3 vs. 3` parametric count fit is immune to unmodeled batch structure or small-df dispersion uncertainty, reporting model-conditional NB calls alongside exact randomization shows directly in the table when discoveries rest entirely on the dispersion model—and when cohort replication (such as the `14` held-out mice at `1,225` within-batch assignments) is large enough for distribution-free and parametric calls to converge.

## Reproduce the comparison

1. Fetch and checksum `bottomly_count_table.txt` and `bottomly_phenodata.txt` using [DATA_PROVENANCE.md](DATA_PROVENANCE.md).
2. Run [baseline/reproduce_bottomly_replication.R](baseline/reproduce_bottomly_replication.R) (`Rscript baseline/reproduce_bottomly_replication.R raw out`) to reproduce all `DESeq2`, `edgeR` QL, exact `1,225`-assignment permutation, leave-one-batch-out, `20`-split null index, and `df`-scaling tables plus the exported Experiment 4 TSVs.
3. Submit the exported `bottomly_exp4_3v3_counts.tsv` and `bottomly_exp4_3v3_metadata.tsv` through the [Lixiviant API quickstart](https://lixiviant.ai/docs/quickstart/) using [lixiviant_request.json](lixiviant_request.json) to obtain the paired model-conditional NB and exact randomization outputs.
4. Re-render the figure from [results/](results/) with `python figures/render.py --results results` (see [figures/README.md](figures/README.md)).

## Interpretation and follow-up

Cross-batch replication is an observational benchmark, not synthetic ground truth. Every Bottomly experiment placed C57BL/6J and DBA/2J libraries on opposite halves of the Illumina GAIIx flowcell (Experiment 4: B6 lanes 6–8, D2 lanes 1–3 and 5; Experiment 6: B6 lanes 1–3 and 5, D2 lanes 6–8; Experiment 7: B6 lanes 1–3, D2 lanes 5–8; lane 4 unused), so validating Experiment 4 against Experiments 6 and 7 tests robustness across reversed lane positions while potentially penalizing true strain effects whose expression interacts with batch or sacrifice time (as seen for circadian and activity-regulated striatal genes). In addition, `14` mice still have finite power (`1,228` of the `9,747` genes not called by either trend in Experiment 4 pass exact within-batch permutation `BH < 0.10` in Experiments 6 and 7, including `1,037` already pointing in the same direction in Experiment 4), so non-replication in 14 mice is an upper bound on the false-discovery fraction rather than an exact FDR estimate.

What settles `3 vs. 3` borderline calls is additional biological replication across independent batches—where `DESeq2 parametric`, `edgeR` QL, Lixiviant Bulk, and exact within-batch randomization all converge—not swapping dispersion smoothers or applying a blanket `useT = TRUE` cutoff.

## Corrections

No corrections recorded yet. Authors and readers are invited to open an issue or email [contact@lixiviant.ai](mailto:contact@lixiviant.ai) to revisit any assumption, subset, or calculation.

[2026 index](../README.md) · [Data provenance](DATA_PROVENANCE.md) · [Summary table](summary_table.csv) · [Baseline](baseline/README.md) · [Results](results/README.md) · [Figures](figures/README.md) · [Expression documentation](https://lixiviant.ai/docs/modules/expression/)
