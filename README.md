# Lixiviant public analyses

Short analyses of open datasets and published benchmarks. Each note starts with the original authors’ question and checks how a stated choice affects a specific result. Where a conclusion depends on an assumption, the note explains what additional evidence could settle it.

## Analyses

### [2026](2026/)

- [Do DESeq2's extra local-trend calls replicate across batches?](2026/2026-12-bottomly-local-trend-replication/) — Mouse striatum bulk RNA-seq (Bottomly et al., 2011, `SRP004777`; following Pachter, 2026). Tests whether the 407 extra Experiment 4 (`3 vs. 3`) `fitType = "local"` calls replicate in the 14 held-out mice from Experiments 6 & 7, across all three leave-one-batch-out folds, and under exact finite-sample randomization.
- [How far can SMN1 lineage and structure markers resolve silent carriers before the 653 kb palindrome takes over?](2026/2026-12-smn-repeat-structure-identifiability/) — Human 5q13 `SMN1`/`SMN2` locus across 438 HPRC release-2 haplotypes and primary GenBank/NCBI T2T great-ape sequences (following Chin, 2026). Quantifies `1+1` non-carrier aliasing across candidate lineage/structure panels, paralog read-length depth bounds (`150 bp`–`15 kb`), `100 kb` vs. `653 kb` physical phasing limits, and upstream-versus-downstream phylogenetic split conflict.

## Suggest a correction or request removal

Open an issue with the note’s title, public accession and the row or assumption you would like us to revisit. For a private correction or removal request, email [contact@lixiviant.ai](mailto:contact@lixiviant.ai). Share public references only in issues. Each amended note records the date and how the change affected the conclusion.

The [MIT license](LICENSE) covers the repository’s original scripts and their usage documentation. Dataset and third-party material rights are recorded separately with each study. Cite the original authors when reusing their work.

[Lixiviant Analyses](https://lixiviant.ai/analyses/) · [Note template](_template/) · [Contribution guide](CONTRIBUTING.md) · [Workflow documentation](https://lixiviant.ai/docs/)
