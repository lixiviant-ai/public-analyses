# Data provenance

This analysis uses the open mouse striatum bulk RNA-seq dataset of Bottomly et al. (2011), distributed via the ReCount resource (Frazee et al., 2011), and reproduces the exact Experiment 4 (`3 vs. 3`) sample subset and gene filter used by Lior Pachter in *Bugs and not bugs in DESeq2 and edgeR* (6 December 2026; companion scripts in `lakigigar/BitsofDNA`). Secondary paired-design `useT = TRUE` checks reference Himes et al. (2014) via Bioconductor `airway` 1.30.0 (GEO `GSE52778`).

| File used | Original authors and citation | Accession or release | Source download URL | Accessed (UTC date) | Bytes | SHA-256 |
| --- | --- | --- | --- | --- | ---: | --- |
| `bottomly_count_table.txt` | Bottomly et al., *PLOS ONE* 6(3):e17820 (2011); summarized in Frazee et al., *BMC Bioinformatics* 12:449 (2011) | SRA `SRP004777` / ReCount v1 (`MD5 39b4147bc462d96692001939516efbde`) | `http://bowtie-bio.sourceforge.net/recount/countTables/bottomly_count_table.txt` | 2026-12-07 | 2,530,647 | `0a806262af4379fabde0819c80cedc367421b0da18afbdfa0ec0670cb81362e8` |
| `bottomly_phenodata.txt` | Bottomly et al. (2011) / Frazee et al. (2011) | SRA `SRP004777` / ReCount v1 (`MD5 b956ca395fe7e727b5fc5df6a29a480c`) | `http://bowtie-bio.sourceforge.net/recount/phenotypeTables/bottomly_phenodata.txt` | 2026-12-07 | 564 | `e740f7e06741cc79feb87d68a9d85e435c4ad89ef1ff02112c4f8b70aa9af6ad` |

Mouse gene symbols (`Vgf`, `Irs2`, `Npas4`, `Per2`, `Zic1`, `Nedd8`, `Itih5`, `Vwa1`, `Alad`, `Cox7a2l`, `Scg5`) were resolved directly from Ensembl stable gene IDs via the Ensembl REST lookup endpoint (`https://rest.ensembl.org/lookup/id`) on 2026-12-07 (`ENSMUSG00000073082` is a retired NCBIM37 / Ensembl release-61 gene identifier from the 2011 ReCount annotation).

## Rights and attribution

- **Bottomly et al. (2011):** Published in *PLOS ONE* under the Creative Commons Attribution (CC BY) license (`https://doi.org/10.1371/journal.pone.0017820`). Original count data are archived in NCBI SRA (`SRP004777`) and redistributed via ReCount (`http://bowtie-bio.sourceforge.net/recount/`). This repository redistributes no raw count matrices; only derived summary statistics, reproduction scripts, and original figures are included.
- **Lior Pachter (2026):** *Bugs and not bugs in DESeq2 and edgeR*, Bits of DNA (6 December 2026, `https://liorpachter.wordpress.com/2026/12/06/bugs-and-not-bugs-in-deseq2-and-edger/`) and companion scripts (`https://github.com/lakigigar/BitsofDNA/tree/master/DEseq2_edgeR`). Credited for the Experiment 4 (`3 vs. 3`) `parametric` versus `local` comparison, the theoretical finite-df downward-bias analysis of `fitType = "local"`, and the 20-split C57BL/6J null benchmark.
- **DESeq2 and edgeR:** Love, Huber & Anders, *Genome Biology* 15:550 (2014); Robinson, McCarthy & Smyth, *Bioinformatics* 26:139–140 (2010) and Chen et al. (2025).
- **Himes et al. (2014):** Secondary paired-design `useT = TRUE` reference uses the published airway smooth muscle dataset (*PLOS ONE* 9:e99625, CC BY; GEO `GSE52778`; Bioconductor `airway` 1.30.0, LGPL).
- **Original scripts and figures:** MIT License (`../../LICENSE`).

## Reconstruct the input

Fetch both ReCount files and verify checksums before running the baseline script:

```sh
mkdir -p raw
curl -fsSL http://bowtie-bio.sourceforge.net/recount/countTables/bottomly_count_table.txt -o raw/bottomly_count_table.txt
curl -fsSL http://bowtie-bio.sourceforge.net/recount/phenotypeTables/bottomly_phenodata.txt -o raw/bottomly_phenodata.txt
```

Expected digests match both Lior Pachter's `fetch_data.sh` (MD5) and the SHA-256 values recorded above.

Ordered sample and feature selections (matching `a6_local_trend.R` and extending to held-out batches):

1. **Full Bottomly matrix:** 36,536 mouse Ensembl genes × 21 samples across three sequencing batches: Experiment 4 (3 C57BL/6J, 4 DBA/2J), Experiment 6 (4 C57BL/6J, 3 DBA/2J), and Experiment 7 (3 C57BL/6J, 4 DBA/2J).
2. **Experiment 4 (`3 vs. 3`, Lior Pachter subset):** First 3 C57BL/6J (`SRX033476`, `SRX033478`, `SRX033479`) and first 3 DBA/2J (`SRX033472`, `SRX033473`, `SRX033474`) samples from Experiment 4; filter `rowSums(counts) >= 10` retains **10,581 genes** (`10,575` of which have non-zero counts in at least 3 of the 6 mice).
3. **Held-out Experiments 6 & 7 (`14` independent mice):** All 7 samples from Experiment 6 (4 B6, 3 D2) and all 7 samples from Experiment 7 (3 B6, 4 D2); filter `rowSums(counts) >= 10` retains **11,540 genes**. Fitted with `~ experiment + strain` (residual `df = 11`) and independently evaluated by exact within-batch stratified permutation across all $\binom{7}{3}\binom{7}{4} = 1,225$ label assignments.
4. **Leave-one-batch-out folds:** All 7 samples of Experiment 4 (`10,713` genes, held-out Exp 6+7), all 7 samples of Experiment 6 (`10,501` genes, held-out Exp 4+7), and all 7 samples of Experiment 7 (`11,140` genes, held-out Exp 4+6), each using the identical `rowSums(counts) >= 10` rule.
5. **Full 21-mouse cohort (`~ experiment + strain`, residual `df = 17`):** Filter `rowSums(counts) >= 10` retains **11,870 genes**.

Software versions for the R baseline (`baseline/sessionInfo.txt`): R `4.6.1`, `DESeq2` `1.52.0`, `edgeR` `4.10.7`, `limma` `3.68.5`, `locfit` `1.5-9.12`.

## Basis for publishing this note

Bottomly et al. (2011) is an open, CC BY-licensed benchmark dataset widely used in differential expression comparisons, and Lior Pachter's December 2026 public report explicitly noted that without external truth labels one could not tell how many of the extra Experiment 4 `fitType = "local"` calls were false. This note contributes an open, reproducible cross-batch replication and finite-sample randomization check on the same public cohort.
