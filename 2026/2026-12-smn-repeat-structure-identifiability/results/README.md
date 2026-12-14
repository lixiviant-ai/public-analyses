# Sanitized public result tables

All CSV files in this directory are derived summary tables produced by `../baseline/reproduce_smn_analysis.py` alongside verified Lixiviant workflow summaries. No raw sequence files, raw assembly contigs, raw HPRC study tables, or raw service receipts are redistributed here.

| File | Description |
| --- | --- |
| `carrier_screening_matrix.csv` | Sensitivity across exact two-copy `SMN1_ex7` chromosomes, Hardy–Weinberg conditional and unconditional `1+1` false-positive aliasing rates, and observed diploid HPRC `1+1` counts across nine marker and read-length rules in AFR (`135` haplotypes, `28` observed `1+1`), non-AFR (`303`, `135`), and all `438` resolved haplotypes (`163`). |
| `two_copy_composition.csv` | Ancestry breakdown of all `62` resolved HPRC chromosomes with `SMN1_ex7 >= 2` (`B1+B2`, other `B`, pure `A+A`, and `h12`-containing), quantifying the `38.7%` non-`B1+B2` and `25.8%` lineage-B-free blind spots. |
| `locus_scale_staircase.csv` | Measured physical spans across the five structural and sequence barriers (`726–729 bp`, `5 kb`, `15 kb`, `70.2 kb` on `42` `B1`-at-`cenSMN` `C0` arms, `594.4–693.8 kb` / `571.6–843.9 kb`), bridging rates at `150 bp`, `20 kb` HiFi, and `100 kb` UL-ONT, and paired Lixiviant workflow verdicts. |
| `paralog_molecule_support.csv` | Genome-wide sliding-window paralog ambiguity and exact per-copy depth envelopes (recomputed directly from primary GenBank `SMN` copies and cross-checked against `sequence.paralog-molecule-support.v1`) across `150 bp`–`15 kb` on `HG01960 mat` (`B1`/`B2`) + `HG03583 hap2` (`SMN2`) and `HG01099 mat` (`A` + `SMN2`). |
| `phylogeny_split_conflict.csv` | Upstream (`0–24,856 bp`), downstream (`24,856–27,926 bp`), and whole-gene (`27,926 bp`) pairwise divergence, quartet site counts, and verified `phylo.sequence.jc.raw` split decisions across primary GenBank human copies and NCBI T2T great-ape `SMN` sequences. |
| `same_hap_a_smn2_divergence.csv` | Multi-population `2- 1+` (`A` + `SMN2`) same-haplotype upstream vs. downstream divergence jumps (`6.7×–51×`) and quartet split inversions across four continental superpopulations (`AMR/PUR`, `EAS/CHS`, `AFR/ACB`, `EUR/GBR`) computed directly from open NCBI GenBank assemblies. |
| `witness_haplotypes.csv` | Nine concrete HPRC haplotypes with GenBank contig accessions, arrangements, arm forms, exon-7/exon-8 copy counts, lineage tags, and measured arm spans explaining the `2+0` vs. `1+1` aliasing and conversion findings. |
