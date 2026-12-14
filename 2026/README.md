# Analyses published in 2026

| Note | Dataset | Scientific question | Finding |
| --- | --- | --- | --- |
| [Do DESeq2's extra local-trend calls replicate across batches?](2026-12-bottomly-local-trend-replication/) | Bottomly et al. (*PLOS ONE*, 2011, CC BY; ReCount `SRP004777`) | How many of the 407 extra `fitType = "local"` calls in Experiment 4 (`3 vs. 3`) replicate across independent sequencing batches? | `local`-only calls replicate at `41.5%` vs. `75.4%` for shared calls in 14 held-out mice (`36.4%` vs. `67.7%` under exact `1,225`-assignment permutation), and the same halving holds in all three batches. |
| [How far can SMN1 lineage and structure markers resolve silent carriers before the 653 kb palindrome takes over?](2026-12-smn-repeat-structure-identifiability/) | HPRC release-2 `SMN` atlas (Chin, 2026; 438 haplotypes) + primary GenBank HPRC R2 & NCBI T2T great-ape `SMN` sequences | How accurately do candidate `A/B`, `B1/B2`, `C0`, and read-length assays separate `2+0` silent carriers from `1+1` non-carriers, and do upstream and downstream `SMN` gene segments confirm opposing histories? | Private `B1+B2` plus exon-8 balance cuts AFR `1+1` aliasing from `51.3%` to `0.00%`, yet `38.7%` of `>=2`-copy chromosomes lack `B1+B2`, `100 kb` reads bridge `cenSMN↔C0` (`70.2 kb`) but `0/270` palindromes (`594–694 kb`), `A/SMN2` needs `15 kb` HiFi vs. `5 kb` for `B1/B2`, and upstream vs. downstream confirm mutually incompatible splits. |

[All analyses](../README.md)
