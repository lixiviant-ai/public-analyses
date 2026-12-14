# How far can SMN1 lineage and structure markers resolve silent carriers before the 653 kb palindrome takes over?

**Public analysis of Chen-Shan Chin (2026), *SMN1 lineages on a mirrored repeat* (`Diploid-Genomics-Inc/smn-repeat-structure`, 438 HPRC release-2 haplotypes), plus primary GenBank HPRC release-2 and NCBI T2T great-ape `SMN` sequences.**

![AFR 1+1 non-carrier aliasing by assay tier and five physical barriers across the SMN locus](figures/smn-repeat-structure-identifiability.png)

## Original study and open questions

Spinal muscular atrophy (SMA) carrier screening based on exon-7 dosage (`SMN1` copy count) cannot separate a `1+1` non-carrier (one `SMN1` copy on each chromosome) from a `2+0` silent carrier (two `SMN1` copies in *cis* on one chromosome and zero on the other). In *SMN1 lineages on a mirrored repeat* ([Chin, 2026](https://github.com/Diploid-Genomics-Inc/smn-repeat-structure); [interactive companion](https://diploid-genomics-inc.github.io/smn-repeat-structure/)), Chen-Shan Chin resolved the 5q13 `SMN` region end to end across **438 HPRC release-2 haplotypes** (`216` individuals with both haplotypes resolved), revealing **33** structural arrangements, a head-to-head mirrored palindrome carrying one `SMN` copy per arm on **270/434** repeat-bearing haplotypes, two `SMN1` sequence lineages (`A` and the predominantly African-ancestry `B`, split into sub-lineages `B1` and `B2`), and an arm-level structural element `X` whose presence (`C1`) splits *NAIP* while its absence (`C0`) travels tightly with `B1` (`41/43` centromeric `B1` arms in AFR, Fisher $p = 2.7 \times 10^{-9}$) and with the common African two-copy `B1+B2` chromosome (`37/48` two-copy AFR haplotypes).

In his Discussion and Limitations, Chin framed three concrete follow-up questions:

1. **Carrier-screening targets:** *"For carrier testing, the lineage of a copy is a second axis beside its count... These are candidate targets for assays that tell a two-copy chromosome from one copy on each, the case dosage misses; each needs testing in families of known phase before use."* How often do `1+1` non-carriers carry those same unphased markers in *trans*, and which physical assays actually separate *cis* (`2+0`) from *trans* (`1+1`)?
2. **Paralog read assignment:** *"For reading reads, structure matters."* At which read lengths (`150 bp` through `15 kb` HiFi) do reads uniquely distinguish `B1`, `B2`, `A`, and `SMN2`?
3. **Gene conversion and the evolutionary tree:** *"With gene conversion active in the region, a single tree is not a single history; trees of the intron 6–exon 8 stretch and of the rest of the gene, and more ape individuals, would test the order"*, alongside his caveat *"Lineages from the same alignment."*

We checked all three questions quantitatively across all 438 resolved haplotypes and 20 primary open GenBank HPRC release-2 `SMN` gene sequences (spanning 12 representative haplotypes across four superpopulations) paired with the four NCBI T2T great-ape `SMN` outgroups, combining a standalone Python baseline with Lixiviant's Variant, Sequence, and Phylogenetics workflows.

---

## Summary of findings

1. **Generic lineage-B and `C0` markers flag `25–57%` of real AFR `1+1` non-carriers—while `B1+B2` private sites plus exon-8 dosage balance cut AFR HPRC aliasing to `0.00%`:**
   - Among the `28` observed diploid AFR `1+1` non-carriers in HPRC, **`16/28` (`57.1%`)** already carry a lineage-B copy, **`11/28` (`39.3%`)** carry `c.*3+80T>G` (`g.27134T>G`), and **`7/28` (`25.0%`)** carry **both lineage B and a `C0` arm** (`HG02559`, `HG02615`, `HG02723`, `HG02809`, `HG03470`, `HG03516`, `NA20282`—six on the same chromosome, one in *trans*). Under Hardy–Weinberg pairing of the `86` single-copy AFR haplotypes, conditional `P(FP | 1+1)` is **`51.3%`** for any lineage-B site, **`37.5%`** for `c.*3+80T>G`, and **`21.8%`** for `B + C0`.
   - The underlying driver is a **`22:2` single-copy asymmetry** in AFR (`22/86` single-copy AFR haplotypes carry `B1`, whereas only `2/86` carry `B2`). Using the **`30` clean `B1/B2` events** in `b1b2_events.tsv` (`15` private to `B2`, `10` private to `B1`)—where `b1b2_sites.tsv` identifies **`3` strictly fixed, non-homopolymer `B2`-private SNVs** (`fB1 = fB2 = fA = fSMN2 = 1.0`: `chr5:70935496` intron 1, `70940327` intron 2a, `70954415` downstream flank) and **`1` strictly fixed `B1`-private SNV** (`chr5:70927685` intron 1), plus `2` near-private SNVs (`70935807` `B2` intron 1, `70948503` `B1` intron 6) with `1.3%` allele sharing in `SMN2` (`fSMN2 = 0.987`)—requiring **both `B1` and `B2`** cuts AFR `P(FP | 1+1)` **43-fold** to **`1.19%`** (`0.483%` unconditional; `0.154%` adding `C0`; `0/28` observed). Note that `B`-side `h21` hybrid copies (e.g., `HG02559 pat h21`) also carry intron-1 `B1` alleles including `chr5:70927685`, though `0` single-copy HPRC haplotypes without a `B1` `SMN1` copy carry a `B`-side `h21` (both AFR single-copy `B2` haplotypes carry `A`/`SMN2`-side `h21` copies). Even at `0.48%`, unconditional `1+1` *in trans* aliasing remains the same order of magnitude as true `B1+B2` `2+0` silent-carrier prevalence (`~0.41%` at HPRC's `1/135 = 0.74%` AFR deletion frequency).
   - **Exon-8 dosage balance (`SMN1_ex8 == SMN1_ex7 == 2`, excluding `h21` hybrids):** Both AFR single-copy `B2` chromosomes (`HG03050 mat`, `HG03453 mat`) are `1+ h21+` (`SMN1_ex7 = 1, SMN1_ex8 = 2`), and `6/7` AFR single-copy `B1`-on-`C0` chromosomes are `1- h21+` (`SMN1_ex7 = 1, SMN1_ex8 = 2`), whereas **`38/38` (`100%`)** of all HPRC `B1+B2` two-copy chromosomes (`37` AFR + `1` AMR) have `h21 = 0` (`SMN1_ex7 = 2, SMN1_ex8 = 2`). Requiring balanced exon-7/exon-8 dosage drops AFR HPRC `B1+B2` *in trans* aliasing to **`0/7,396` (`0.000%`)**—with two clinical caveats: this filter assumes the paired `0`-copy deletion chromosome does not itself carry an `h21` hybrid (`0/2` observed in HPRC), and `SMN2` copy number varies independently across `0`-copy chromosomes (`1` on `HG03583 hap2` vs. `3` on `HG02132 pat`) so `SMN2` dosage cannot separate `2+0` from `1+1`.
   - **Pan-ethnic witness and non-B blind spot:** Across all `438` haplotypes, **`HG00128 hap2`** (`EUR/GBR`, `2- 1+`, `B2`, `h21 = 0`) paired with **`HG02809 pat`** (`AFR/GWD`, `2- 1+`, `C0|T0`, `B1`, `c.*3+80G`, `h21 = 0`) reproduces the complete unphased `B1 + B2 + C0 + c.*3+80G + balanced ex7/ex8` signature (`2/139,876` ordered pan-ethnic `1+1` pairs) of a true `2+0` carrier such as `HG01960 mat` (`1- 1+`, `B1+B2`, `C0|T1`) + `HG03583 hap2` (`2-`, 0-copy). Separately, **`24/62` (`38.7%`)** of all `>=2`-copy `SMN1` chromosomes in HPRC lack the `B1+B2` pair (`11/48 = 22.9%` in AFR; `13/14 = 92.9%` outside AFR), and **`16/62` (`25.8%`)** carry zero lineage-B copies (`4/48` AFR; `12/14 = 85.7%` non-AFR, mostly `A+A` on `C1` arms).

2. **Five physical scale barriers (`728 bp → 5 kb → 15 kb → 70.2 kb → 594–694 kb`) separate what each sequencing technology can resolve:**
   - **`726–729 bp` (Exon 7 ↔ Exon 8):** Across all `20` primary GenBank copies, `c.840` and `c.*239` lie **`726–729 bp` apart (median `728 bp`; `726 bp` on `B1` copies and `HG02559 pat h21` due to a 2-bp intron-7 deletion, `728 bp` on `A`/`B2`/`SMN2`, `729 bp` on `HG00097 hap1 A`)**—unbridged by `150–300 bp` short reads, which cannot separate `SMN1 + SMN2` from `h12 + h21`. `sequence.design-window-seeds.v1` selects a `1 kb` exon 7–8 amplicon (`cost = 2`) as the minimum-cost resolution for exon-7/8 cis phase, and a `28 kb` full-gene HiFi amplicon (`cost = 9`) for full 5'UTR-to-exon-8 gene-body phasing.
   - **`5 kb` vs. `15 kb` (Paralog depth identifiability):** Directly querying exact zero-mismatch read placements on primary GenBank DNA sequences (`30` uniform molecules across the `27.9 kb` gene body; recomputed in `baseline/reproduce_smn_analysis.py` and verified with `sequence.paralog-molecule-support.v1`) shows that `150 bp` reads leave `84.3%` of `HG01960 mat B1` windows identical to `B2` or `SMN2` (feasible depth envelopes **`[0, 28]`** for `B1` and `B2` out of `10` true molecules each). Because `B1` and `B2` diverge across introns 1–6 (`0.97/kb`), **`5 kb` reads already collapse `B1/B2/SMN2` depth bounds to `[10, 10]` (`NECESSARY`)**. By contrast, on the commonest global chromosome (`HG01099 mat`, `A + SMN2`), `A` and `SMN2` differ at only **`0.12/kb` (`3` bases across `24,854 bp`) upstream**, leaving **`45.8%` of `5 kb` windows identical** (envelope **`[8, 22]`** out of `15` true molecules each) and requiring **`15 kb` HiFi** to reach **`[15, 15]` (`NECESSARY`)**.
   - **`70.2 kb` (`cenSMN B1 ↔ C0/NAIP` boundary) vs. `594–694 kb` (`cenSMN ↔ telSMN` palindrome):** Across all **`42`** `B1`-at-`cenSMN` `C0` arms in `arm_elements.tsv` (matching Chin's `42` `B1`-on-`C0` arms), `cenSMN` sits **`70.2 kb`** (`70.16–70.20 kb`) from the `NAIP`/core boundary (`0/42` bridged by `20 kb` HiFi; **`42/42 = 100%`** bridged by `100 kb` ultra-long ONT; the `3/3` swapped `B2`-at-`cenSMN` `C0` arms also sit at `70.2 kb`, and all `78/78` `C0` arms sit at `69.4–70.3 kb`). That `100 kb` bridge immediately breaks the pan-ethnic `HG00128 hap2 + HG02809 pat` alias—because on `HG02809 pat`, `SMN2` (not `B1`) sits on the `C0` arm—yielding `0/139,876` HPRC `1+1` aliases once paired with exon-8 balance. Yet across all `38` `B1+B2` chromosomes, `cenSMN` and `telSMN` sit **`594.4–693.8 kb` apart (median `652.8 kb`; `571.6–843.9 kb`, median `613.7 kb` across all `270` palindromes)**, so **`0/270` (`0%`)** are bridged at `100 kb`. `variant.design_distinguishing_assay` confirms that even a `100 kb` menu linking *both* `cenSMN_B1 ↔ arm_C0_NAIP` (`70.2 kb`) and `telSMN_B2 ↔ arm_T1_Xd` (`69.7 kb`) remains `UNRESOLVABLE_WITH_MENU` for *cis* versus *trans* parity; adding parental trio phasing (`cost = 6`) or a `>700 kb` optical-map/spanning bridge (`cost = 10`) yields `OPTIMAL_DESIGN`.

3. **Two mutually incompatible splits inhabit one gene across four continental ancestries, explaining both the `15 kb` paralog gap and the uncertain ape root:**
   - Partitioning the primary GenBank human copies and four NCBI T2T great-ape `SMN` gene bodies at intron 6 (`0–24,856 bp` upstream vs. `24,856–27,926 bp` downstream, immediately preceding the `13` fixed `SMN1`/`SMN2` paralog sites) reveals a sharp divergence jump on `2- 1+` (`A + SMN2`) chromosomes across **all four continental superpopulations tested** ([results/same_hap_a_smn2_divergence.csv](results/same_hap_a_smn2_divergence.csv)): **`0.12 → 6.19/kb` (`51×`)** on `AMR/PUR HG01099 mat`, **`0.28 → 6.19/kb` (`22×`)** on `EAS/CHS HG00408 mat`, **`0.44 → 6.19/kb` (`14×`)** on `AFR/ACB HG01884 mat`, and **`0.68 → 4.56/kb` (`6.7×`)** on `EUR/GBR HG00097 hap1` (cross-donor non-mosaic `A` vs. `SMN2` is `0.24–0.48/kb` upstream → `5.86–6.19/kb` downstream, and `2.93–3.26/kb` downstream for mosaic `HG01960 pat A1`, consistent with active upstream homogenization / gene conversion).
   - Running `phylo.sequence.jc.raw` on `(HG01099_mat_A, HG01960_mat_B1, HG01099_mat_SMN2, ape_chimp)` confirms **two directly contradictory splits** at family error bound `0.05`: **`{A, SMN2} | {B1, chimp}`** upstream (`19,544` evaluation sites; `11` vs. `0` quartet-informative sites; `{A, SMN2} | {B1, B2}` also confirmed `11` vs. `0`) versus **`{A, B1} | {SMN2, chimp}`** downstream (`2,454` evaluation sites; `7` vs. `0` sites; also `{A, B2} | {SMN2, chimp}` and cross-donor `{HG03017_pat_A1, HG02809_pat_B1} | {HG03583_hap2_SMN2, ape_bonobo}` downstream). The same quartet inversion holds across every cut position in a **`1.36 kb` intron-6 plateau (`23,500–24,856 bp`, invariant `0:11:0` upstream vs. `7:0:0` downstream)** and repeats in `EAS` (`0:9`→`7:0`), `AFR` (`1:8`→`7:0`), and `EUR` (`0:8`→`5:1`). On the whole gene (`21,998` evaluation sites), the 8× longer upstream tract masks the downstream conflict for `B1` and cancels it completely for `B2` (unresolved).
   - **Great-ape root and alignment-free check:** Across `(HG01099_mat_A, ape_chimp, ape_gorilla, ape_orangutan)`, `18` complete sites support `{Human, chimp} | {gorilla, orangutan}` against `12` for `{Human, gorilla}` and `10` for `{Human, orangutan}`; both `phylo.sequence.jc.raw` and `phylo.sequence.tn93.raw` leave the ape root **completely unresolved (`0` splits confirmed)** in whole, upstream, and downstream partitions—showing that IQ-TREE's `89%` ultrafast bootstrap placing gorilla sister to human copies does not survive finite-sample split bounds. Adding `h21` hybrid copies (`HG03050_mat_h21`, `HG02559_pat_h21`) collapses even the `SMN2` split. Finally, under alignment-free JC+TKF91 bounds (`sequence.alignment-uniform-phylogeny.v1` on unaligned `350 bp` windows), both regions return `ABSTAIN`, quantifying Chin's Limitation #2: at `~1.1/kb` human lineage divergence, split confirmation relies on a fixed orthologous homology alignment (underscoring his homopolymer flagging of `15/30` clean `B1/B2` events).

---

## Detailed tables

### 1. Silent-carrier (`2+0`) sensitivity vs. `1+1` non-carrier aliasing across 438 HPRC haplotypes

Full cohort breakdown across AFR (`135` haplotypes, `28` observed diploid `1+1`), non-AFR (`303`, `135`), and pan-ethnic (`438`, `163`) is in [results/carrier_screening_matrix.csv](results/carrier_screening_matrix.csv).

| Assay rule | AFR `2+0` sens (`n=48`) | AFR HWE `P(FP \| 1+1)` | AFR HWE `P(1+1 & FP)` | Observed AFR `1+1` (`n=28`) | Pan-ethnic `2+0` sens (`n=61`) | Pan-ethnic HWE `P(FP \| 1+1)` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Any lineage-B site (5'UTR/intron 1) | `44/48` (`91.7%`) | `51.33%` | `20.83%` | `16/28` (`57.1%`) | `46/61` (`75.4%`) | `14.41%` |
| `c.*3+80T>G` (`g.27134T>G`) | `40/48` (`83.3%`) | `37.48%` | `15.21%` | `11/28` (`39.3%`) | `41/61` (`67.2%`) | `9.39%` |
| Lineage B + `C0` arm (intact *NAIP*) | `38/48` (`79.2%`) | `21.78%` | `8.84%` | `7/28` (`25.0%`) | `39/61` (`63.9%`) | `4.64%` |
| Private `B1 + B2` markers (unphased) | `37/48` (`77.1%`) | `1.19%` | `0.48%` | `0/28` (`0.0%`) | `38/61` (`62.3%`) | `0.10%` |
| Private `B1 + B2 + C0` arm | `37/48` (`77.1%`) | `0.38%` | `0.15%` | `0/28` (`0.0%`) | `38/61` (`62.3%`) | `0.03%` |
| Private `B1 + B2` + exon-8 balance | `37/48` (`77.1%`) | `0.00%` | `0.00%` | `0/28` (`0.0%`) | `38/61` (`62.3%`) | `0.02%` (`24/139,876`) |
| `B1 + B2 + C0` + exon-8 balance | `37/48` (`77.1%`) | `0.00%` | `0.00%` | `0/28` (`0.0%`) | `38/61` (`62.3%`) | `0.001%` (`2/139,876`)* |
| `100 kb` ONT `B`-on-`C0` + `B1 + B2` + ex8 | `37/48` (`77.1%`) | `0.00%` | `0.00%` | `0/28` (`0.0%`) | `38/61` (`62.3%`) | `0.000%` (`0/139,876`) |

*\*Pan-ethnic unphased witness: `HG00128 hap2` (`EUR/GBR`, `2- 1+`, `B2`, `h21 = 0`) + `HG02809 pat` (`AFR/GWD`, `2- 1+`, `C0|T0`, `B1`, `c.*3+80G`, `h21 = 0`). Sensitivity denominators above count exact two-copy (`SMN1_ex7 = 2`) chromosomes (`61` total; one additional SAS chromosome, `HG02698 pat`, carries `SMN1_ex7 = 3` via `1- h12+ 1+` with zero lineage-B copies). Note also that `NA18879 hap1` (`AFR/YRI`, `1- 1+`, `C0|T0`) carries `B1+B2` without `c.*3+80T>G`, and `3` of the `38` `B1+B2` chromosomes (`HG02818 mat`, `HG03139 hap1`, `NA18522 hap2`) place `B2` at `cenSMN` and `B1` at `telSMN`.*

### 2. Non-`B1+B2` and lineage-B-free blind spot across all `62` chromosomes with `SMN1_ex7 >= 2`

Full ancestry counts are in [results/two_copy_composition.csv](results/two_copy_composition.csv).

| Superpopulation | Resolved haps | `>=2`-copy `SMN1_ex7` | `B1 + B2` | Other `B` (`B1`/`B2` only) | Pure `A` (no `B`) | `A + h12` (no `B`) | Missing `B1+B2` | Zero lineage `B` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `AFR` | 135 | 48 | 37 | 7 | 4 | 0 | `22.9%` | `8.3%` |
| `AMR` | 80 | 5 | 1 | 1 | 2 | 1 | `80.0%` | `60.0%` |
| `EAS` | 94 | 1 | 0 | 0 | 1 | 0 | `100.0%` | `100.0%` |
| `EUR` | 53 | 1 | 0 | 0 | 1 | 0 | `100.0%` | `100.0%` |
| `SAS` | 70 | 7 | 0 | 0 | 6 | 1 | `100.0%` | `100.0%` |
| **All resolved** | **438** | **62** | **38** | **8** | **14** | **2** | **`38.7%`** | **`25.8%`** |

### 3. Primary GenBank read-length paralog depth bounds (`sequence.paralog-molecule-support.v1`)

Each panel samples `30` uniform molecules directly from primary GenBank `SMN` gene-body sequences (`10` per copy for `HG01960 mat B1`/`B2` + `HG03583 hap2 SMN2`, threshold `>= 8`; `15` per copy for `HG01099 mat A` + `SMN2`, threshold `>= 12`; zero-mismatch placement). Whole-gene window ambiguity is the fraction of `L`-bp sliding windows on the focal `SMN1` copy (`B1` or `A`) occurring verbatim in another paralog in the panel; all feasible depth envelopes are recomputed directly in `baseline/reproduce_smn_analysis.py` and match `sequence.paralog-molecule-support.v1`. Full metrics are in [results/paralog_molecule_support.csv](results/paralog_molecule_support.csv) and [results/locus_scale_staircase.csv](results/locus_scale_staircase.csv).

| Primary GenBank panel | Read length | Whole-gene window ambiguity | Ambiguous molecules (`/30`) | Lixiviant status | Feasible depth bounds (per copy) |
| --- | ---: | ---: | ---: | --- | --- |
| `HG01960 mat (B1, B2)` + `HG03583 hap2 (SMN2)` | `150 bp` | `84.3%` | `28/30` | `POSSIBLE_NONNECESSARY` | `B1: [0, 28]` · `B2: [0, 28]` · `SMN2: [2, 26]` |
| `HG01960 mat (B1, B2)` + `HG03583 hap2 (SMN2)` | `300 bp` | `69.4%` | `22/30` | `POSSIBLE_NONNECESSARY` | `B1: [2, 21]` · `B2: [2, 24]` · `SMN2: [4, 22]` |
| `HG01960 mat (B1, B2)` + `HG03583 hap2 (SMN2)` | `1 kb` | `27.9%` | `6/30` | `POSSIBLE_NONNECESSARY` | `B1: [9, 13]` · `B2: [7, 13]` · `SMN2: [8, 12]` |
| `HG01960 mat (B1, B2)` + `HG03583 hap2 (SMN2)` | `5 kb` | `0.0%` | `0/30` | `NECESSARY` | `B1: [10, 10]` · `B2: [10, 10]` · `SMN2: [10, 10]` |
| `HG01099 mat (A, SMN2)` | `150 bp` | `90.5%` | `26/30` | `POSSIBLE_NONNECESSARY` | `A: [2, 28]` · `SMN2: [2, 28]` |
| `HG01099 mat (A, SMN2)` | `1 kb` | `76.9%` | `24/30` | `POSSIBLE_NONNECESSARY` | `A: [3, 27]` · `SMN2: [3, 27]` |
| `HG01099 mat (A, SMN2)` | `5 kb` | `45.8%` | `14/30` | `POSSIBLE_NONNECESSARY` | `A: [8, 22]` · `SMN2: [8, 22]` |
| `HG01099 mat (A, SMN2)` | `15 kb` | `0.0%` | `0/30` | `NECESSARY` | `A: [15, 15]` · `SMN2: [15, 15]` |

### 4. Upstream vs. downstream phylogenetic split conflict (`phylo.sequence.jc.raw`)

Full results across all 13 quartet-region runs are in [results/phylogeny_split_conflict.csv](results/phylogeny_split_conflict.csv).

| Quartet (primary GenBank + NCBI T2T apes) | Partition (`bp`) | Pairwise `A`–`SMN2` (`/kb`) | Quartet site counts (`12\|34` : `13\|24` : `14\|23`) | Eval sites | `phylo.sequence.jc.raw` confirmed split (`delta = 0.05`) |
| --- | --- | ---: | :---: | ---: | --- |
| `(A, B1, SMN2, chimp)` | Whole (`27,926`) | `0.79` | `7 : 11 : 0` | `21,998` | `{A, SMN2} \| {B1, chimp}` |
| `(A, B1, SMN2, chimp)` | Upstream (`24,856`) | `0.12` | `0 : 11 : 0` | `19,544` | **`{A, SMN2} \| {B1, chimp}`** |
| `(A, B1, SMN2, chimp)` | Downstream (`3,070`) | `6.19` | `7 : 0 : 0` | `2,454` | **`{A, B1} \| {SMN2, chimp}`** *(contradicts upstream)* |
| `(A, B2, SMN2, chimp)` | Whole (`27,926`) | `0.79` | `6 : 9 : 0` | `21,999` | Unresolved *(opposing signals cancel)* |
| `(A, B2, SMN2, chimp)` | Downstream (`3,070`) | `6.19` | `6 : 1 : 0` | `2,455` | **`{A, B2} \| {SMN2, chimp}`** |
| `(A, B1, B2, SMN2)` | Upstream (`24,856`) | `0.12` | `0 : 0 : 11` | `19,869` | **`{A, SMN2} \| {B1, B2}`** |
| Cross-donor `(3017_A, 2809_B1, 3583_SMN2, bonobo)` | Downstream (`3,070`) | `5.86` | `7 : 0 : 0` | `2,454` | **`{A, B1} \| {SMN2, bonobo}`** |
| `(Human_A, chimp, gorilla, orangutan)` | Whole (`27,926`) | — | `18 : 12 : 10` | `20,075` | **Unresolved** *(also unresolved under TN93 & in both halves)* |

---

## Scope and limitations

- **Cohort sampling and Hardy–Weinberg estimates:** HPRC release 2 is a diverse reference panel, not a population-representative clinical screening cohort (`n = 135` AFR haplotypes, `n = 1` AFR 0-copy haplotype). Conditional `P(FP | 1+1)` and observed diploid counts (`n = 28` AFR `1+1`) reflect allele frequencies in HPRC release 2; absolute `2+0` versus `1+1` predictive values in clinical practice depend on local population deletion carrier frequencies and admixture.
- **Assembly-only premise:** As Chin emphasizes in his Limitations, the HPRC assemblies are read as released without raw-read re-verification of every copy junction or repeat span.
- **Declared-model workflow scope:** Each Lixiviant workflow decision (`variant.design_distinguishing_assay`, `sequence.paralog-molecule-support.v1`, `sequence.design-window-seeds.v1`, `sequence.alignment-uniform-phylogeny.v1`, `phylo.sequence.jc.raw`, `phylo.sequence.tn93.raw`, `phylo.network.dna.raw`) holds strictly under its stated input panel, read-placement cost budget, and substitution/indel model. In particular, `variant.design_distinguishing_assay` establishes that no `<=100 kb` arm-to-junction menu resolves *cis* versus *trans* parity unconditionally; empirical rarity of a `1- 2+` (`B1`-on-`C0` without `h21`) chromosome is a population-frequency property outside deterministic parity models.
- **Level-1 network power:** Screening five taxa (`A`, `B1`, `B2`, `SMN2`, `chimp`) across a concatenated `7,570 bp` upstream+downstream window with `phylo.network.dna.raw` returns `SELF_VERIFIED_PARTIAL` (unresolved scaffold), reflecting that `7–11` informative sites are sufficient to confirm opposite unrooted splits in separate partitions under JC but too few to resolve a full Level-1 cycle scaffold unconditionally.

---

## Files and reproduction

- Top-level summary: [summary_table.csv](summary_table.csv)
- Provenance, checksums, primary GenBank accessions, and license notes: [DATA_PROVENANCE.md](DATA_PROVENANCE.md)
- Standalone Python 3 reproduction script: [baseline/reproduce_smn_analysis.py](baseline/reproduce_smn_analysis.py) ([baseline/README.md](baseline/README.md))
- Primary Lixiviant assay-design request: [lixiviant_request.json](lixiviant_request.json)
- Sanitized result tables: [results/](results/README.md) ([carrier_screening_matrix.csv](results/carrier_screening_matrix.csv), [two_copy_composition.csv](results/two_copy_composition.csv), [locus_scale_staircase.csv](results/locus_scale_staircase.csv), [paralog_molecule_support.csv](results/paralog_molecule_support.csv), [phylogeny_split_conflict.csv](results/phylogeny_split_conflict.csv), [same_hap_a_smn2_divergence.csv](results/same_hap_a_smn2_divergence.csv), [witness_haplotypes.csv](results/witness_haplotypes.csv))
- Figure script and dark-plate artwork: [figures/render.py](figures/render.py) ([figures/README.md](figures/README.md))
