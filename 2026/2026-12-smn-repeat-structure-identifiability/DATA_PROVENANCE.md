# Data provenance

This analysis examines the 5q13 `SMN1`/`SMN2` locus across 438 resolved Human Pangenome Reference Consortium (HPRC) release-2 haplotypes (Lucas et al., 2026; Liao et al., 2023), building directly on Chen-Shan Chin's public study *SMN1 lineages on a mirrored repeat: the large-scale structure of the SMN region against the SMN gene sequence in 438 assembled human haplotypes* (`Diploid-Genomics-Inc/smn-repeat-structure`, main branch commit `b9e1d0dade687c30610a96ddd22fa70450e5d28f`, released 2 December 2026). All sequence-level paralog read-length and phylogenetic split checks run directly on primary open HPRC release-2 GenBank contig sequences fetched from NCBI E-utilities together with the four public-domain NCBI T2T great-ape `SMN` gene sequences (Yoo et al., 2025).

## Upstream cohort tables and great-ape outgroup FASTAs

Repository commit: `https://github.com/Diploid-Genomics-Inc/smn-repeat-structure/tree/b9e1d0dade687c30610a96ddd22fa70450e5d28f`

| File used | Original source and license | Accessed (UTC date) | Bytes | SHA-256 |
| --- | --- | --- | ---: | --- |
| `tables/haplotype_copy_counts.tsv` | Chin (2026), HPRC release-2 SMN atlas (`CC BY-NC 4.0`) | 2026-12-14 | 59,988 | `a8d762c49e074361789aae0c533a8ffa09609294012b77dd9d47084dd4092d5f` |
| `results/sv/marker_lineage.tsv` | Chin (2026) (`CC BY-NC 4.0`) | 2026-12-14 | 55,304 | `d254673f4130731f75572a2eb89f256baac497fb2066cd814c279f57956158fb` |
| `results/sv/copy_labels.tsv` | Chin (2026) (`CC BY-NC 4.0`) | 2026-12-14 | 95,017 | `19c47c6bd908ba006aaea1dbbb5175a9d98c7f763b590943f9c1daa75dea0aaf` |
| `results/sv/arm_elements.tsv` | Chin (2026) (`CC BY-NC 4.0`) | 2026-12-14 | 78,436 | `80b35aab6b1beaaec9c51979c692f0cb167084bbf12e6c110d3ae76f49171c95` |
| `results/sv/b1b2_events.tsv` | Chin (2026) (`CC BY-NC 4.0`) | 2026-12-14 | 6,280 | `06d292f00a293c3f9cd35ce4604fef3e7d4889e57fea909fd66968e8a559aacc` |
| `results/sv/b1b2_sites.tsv` | Chin (2026) (`CC BY-NC 4.0`) | 2026-12-14 | 8,696 | `e3efce72a171ffa7a692a8cf8e669db54c5b7d80cf54046745991eae8e0b89f8` |
| `results/sv/lineage_haplotypes.tsv` | Chin (2026) (`CC BY-NC 4.0`) | 2026-12-14 | 32,493 | `025dd4ffe426d42e15c488b31eb6b696ef2522b5e84ef112e92b4b3a4bbe57df` |
| `results/copies/copy_calls.tsv` | Chin (2026) (`CC BY-NC 4.0`) | 2026-12-14 | 237,607 | `60270b6c3a2c26373f55515b30155f2f18c7ad47f367a98c69530bf7f8021e68` |
| `data/hprc_r2_contigs_used.tsv` | HPRC release-2 contig index (`CC BY-NC 4.0` table indexing public GenBank accessions) | 2026-12-14 | 60,331 | `3f6ebe287e0c2a1db96e1542548abd1ca1f3ea552efaa3d1f7c85e43663d2913` |
| `data/outgroup/chimp_SMN_NC_072402.2_44952275-44984075.fa` | NCBI RefSeq T2T-CHIMP (`NC_072402.2`, Yoo et al., 2025; NCBI Public Domain) | 2026-12-14 | 32,389 | `9468d627bd7ebcd2778d96900f97b217c5b95ba2bdbb01ab07ec95a461a36f5f` |
| `data/outgroup/bonobo_SMN_NC_073253.2_44219236-44251088.fa` | NCBI RefSeq T2T-BONOBO (`NC_073253.2`, Yoo et al., 2025; NCBI Public Domain) | 2026-12-14 | 32,423 | `526c6369235b31b75900fabdce0c3f725bd2caba3bc667fa7d3635e9b6404543` |
| `data/outgroup/gorilla_SMN_NC_073243.2_40547264-40579042.fa` | NCBI RefSeq T2T-GORILLA (`NC_073243.2`, Yoo et al., 2025; NCBI Public Domain) | 2026-12-14 | 32,374 | `311844c2c0638f55f638c45842dcb5f498ebdf065cee48c1cd777b07c79165f6` |
| `data/outgroup/orangutan_SMN_NC_071989.2_78863266-78894775_rc.fa` | NCBI RefSeq T2T-ORANGUTAN (`NC_071989.2`, Yoo et al., 2025; NCBI Public Domain) | 2026-12-14 | 32,092 | `19aeeeba4538a404ed913bc252497e77064bbb01c7a8063f50172c0a6b594f6d` |

## Primary GenBank HPRC release-2 `SMN` copy sequences

All 20 human `SMN` gene-body sequences used in the read-length paralog support, multi-population conversion, and upstream-versus-downstream phylogenetic analyses were retrieved directly from NCBI GenBank (`https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore`) on `2026-12-14` using the open HPRC release-2 contig accessions below (1-based closed coordinates):

| Panel label | HPRC haplotype | Superpop / pop | GenBank accession | 1-based contig span | Strand | Class / lineage | Length (bp) |
| --- | --- | --- | --- | --- | --- | --- | ---: |
| `HG01099_mat_A` | `HG01099 mat` | AMR / PUR | `JBHDRQ010000003.1` | `72908375-72936300` | `+` | `SMN1` (`A`) | 27,926 |
| `HG01099_mat_SMN2` | `HG01099 mat` | AMR / PUR | `JBHDRQ010000003.1` | `72294841-72322769` | `-` | `SMN2` | 27,929 |
| `HG01960_mat_B1` | `HG01960 mat` | AFR / ACB | `CM088673.1` | `71553671-71581615` | `-` | `SMN1` (`B1`) | 27,945 |
| `HG01960_mat_B2` | `HG01960 mat` | AFR / ACB | `CM088673.1` | `72209711-72237645` | `+` | `SMN1` (`B2`) | 27,935 |
| `HG01960_pat_A1` | `HG01960 pat` | AFR / ACB | `CM088645.1` | `72355833-72383762` | `-` | `SMN1` (`A`) | 27,930 |
| `HG03017_pat_A1` | `HG03017 pat` | SAS / PJL | `CM088911.1` | `71995903-72023826` | `-` | `SMN1` (`A`) | 27,924 |
| `HG02809_pat_B1` | `HG02809 pat` | AFR / GWD | `CM088344.1` | `73232156-73260088` | `+` | `SMN1` (`B1`) | 27,933 |
| `HG02809_pat_SMN2` | `HG02809 pat` | AFR / GWD | `CM088344.1` | `72557428-72585357` | `-` | `SMN2` | 27,930 |
| `HG00128_hap2_B2` | `HG00128 hap2` | EUR / GBR | `CM090095.1` | `71564359-71592298` | `+` | `SMN1` (`B2`) | 27,940 |
| `HG03050_mat_B2` | `HG03050 mat` | AFR / GWD | `CM098776.1` | `71641405-71669338` | `+` | `SMN1` (`B2`) | 27,934 |
| `HG03050_mat_h21` | `HG03050 mat` | AFR / GWD | `CM098776.1` | `72158460-72186379` | `+` | `h21` hybrid | 27,920 |
| `HG03583_hap2_SMN2` | `HG03583 hap2` | AFR / MSL | `JBHIKB010000004.1` | `49147456-49175384` | `-` | `SMN2` | 27,929 |
| `HG02559_pat_B1` | `HG02559 pat` | AFR / ACB | `JAGYVK020000033.1` | `71211008-71238945` | `-` | `SMN1` (`B1`) | 27,938 |
| `HG02559_pat_h21` | `HG02559 pat` | AFR / ACB | `JAGYVK020000033.1` | `71845759-71873681` | `+` | `h21` hybrid | 27,923 |
| `HG00408_mat_A` | `HG00408 mat` | EAS / CHS | `CM085968.1` | `71762398-71790324` | `+` | `SMN1` (`A`) | 27,927 |
| `HG00408_mat_SMN2` | `HG00408 mat` | EAS / CHS | `CM085968.1` | `71166726-71194653` | `-` | `SMN2` | 27,928 |
| `HG01884_mat_A` | `HG01884 mat` | AFR / ACB | `CM086421.1` | `71683490-71711414` | `+` | `SMN1` (`A`) | 27,925 |
| `HG01884_mat_SMN2` | `HG01884 mat` | AFR / ACB | `CM086421.1` | `71029172-71057100` | `-` | `SMN2` | 27,929 |
| `HG00097_hap1_A` | `HG00097 hap1` | EUR / GBR | `CM094063.1` | `71958746-71986674` | `+` | `SMN1` (`A`) | 27,929 |
| `HG00097_hap1_SMN2` | `HG00097 hap1` | EUR / GBR | `CM094063.1` | `71324788-71352717` | `-` | `SMN2` | 27,930 |

## Rights, licensing, and attribution

- **Chen-Shan Chin / Diploid Genomics Inc. (2026):** *SMN1 lineages on a mirrored repeat: the large-scale structure of the SMN region against the SMN gene sequence in 438 assembled human haplotypes* (`https://github.com/Diploid-Genomics-Inc/smn-repeat-structure`; interactive guide `https://diploid-genomics-inc.github.io/smn-repeat-structure/`). Dual-licensed: code in `scripts/` is under the **MIT License**; manuscript, figures, and derived result/study tables (`note/`, `figures/`, `results/`, `tables/`, `data/hprc_r2_contigs_used.tsv`) are under **Creative Commons Attribution-NonCommercial 4.0 International (`CC BY-NC 4.0`, `https://creativecommons.org/licenses/by-nc/4.0/`)**. This repository redistributes **zero bytes** of any `CC BY-NC 4.0` file (`note/`, `figures/`, `results/`, `tables/`, or `data/hprc_r2_contigs_used.tsv`). Readers reproducing the cohort summary tables fetch the upstream tables directly from `Diploid-Genomics-Inc/smn-repeat-structure` under their upstream license; all sequence-level paralog read-length, multi-population conversion, and phylogenetic split calculations run directly on open NCBI GenBank HPRC release-2 and NCBI Public Domain T2T great-ape sequences.
- **HPRC release-2 assemblies:** Lucas et al. (2026) and Liao et al. (*Nature* 617:312–324, 2023), openly deposited in NCBI GenBank.
- **Great-ape T2T assemblies:** Yoo et al. (*Nature*, 2025), NCBI RefSeq records (`NC_072402.2`, `NC_073253.2`, `NC_073243.2`, `NC_071989.2`), NCBI Public Domain (`THIRD_PARTY_NOTICES.md`).
- **Prior `SMN1`/`SMN2` references cited in context:** Chen et al. (*Am J Hum Genet* 110:241–257, 2023); Luo et al. (*Genet Med* 16:149–156, 2014); Berzal-Serrano et al. (2026); Suzuki et al. (2026).
- **Original scripts and figures in this note:** MIT License (`../../LICENSE`).

## Basis for publishing this note

Chen-Shan Chin released the 438-haplotype HPRC `SMN` study openly on GitHub with an explicit public invitation (*"Open review & collaborators welcome!"*), flagging three open methodological questions: evaluating the candidate `A/B`, `B1`/`B2`, and `C0` carrier-screening targets against `2+0` versus `1+1` genotypes, quantifying read-mapping ambiguity across paralogous copies, and testing whether upstream and downstream segments of the `SMN` gene tell conflicting evolutionary histories under gene conversion. This note is shared as an open scientific review contributing reproducible quantitative checks on all three questions. For any attribution update, correction, or removal request, open a GitHub issue or email [contact@lixiviant.ai](mailto:contact@lixiviant.ai).
