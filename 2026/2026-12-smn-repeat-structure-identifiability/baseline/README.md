# Baseline reproduction

This folder holds the standalone Python 3 reproduction script (`reproduce_smn_analysis.py`) that regenerates all seven tables in `../results/` and `../summary_table.csv` using only the Python 3 standard library under `TZ=UTC`.

## Inputs

1. **HPRC release-2 SMN tables** from Chen-Shan Chin's repository (`Diploid-Genomics-Inc/smn-repeat-structure`, commit `b9e1d0dade687c30610a96ddd22fa70450e5d28f`), plus the four NCBI public-domain T2T great-ape `SMN` gene FASTAs (`data/outgroup/`). See `../DATA_PROVENANCE.md` for exact URLs, byte counts, SHA-256 checksums, and license notices.
2. **Primary GenBank HPRC release-2 `SMN` copy FASTAs** (20 human `SMN1`, `SMN2`, and `h21` gene copies across 12 representative haplotypes, fetched directly from NCBI E-utilities by contig accession and coordinates from `data/hprc_r2_contigs_used.tsv` and `results/copies/copy_calls.tsv`).

## Run

```sh
TZ=UTC python3 baseline/reproduce_smn_analysis.py \
  --raw-dir /path/to/smn-repeat-structure \
  --genbank-dir /path/to/genbank_cache \
  --out-dir . \
  --fetch-genbank
```

Omit `--fetch-genbank` once the 20 primary GenBank FASTAs are cached in `--genbank-dir`. All empirical cohort counts, arm spans, exact paralog depth envelopes, multi-population conversion ratios, and quartet site counts are recomputed from scratch and cross-checked by built-in assertions.

## Reproducing the Lixiviant API workflow checks

Every Lixiviant workflow result cited in the note and `../results/` was produced using the live catalogue workflow versions verified on `2026-12-14`:

- `variant.design_distinguishing_assay` (version `1`): 4-landmark diploid parity graph (`cenSMN_B1`, `arm_C0_NAIP`, `telSMN_B2`, `arm_T1_Xd`) evaluated across three physical menus (`100 kb` ultra-long ONT arm-to-junction bridges only; clinical reflex adding parental trio phasing and `>700 kb` spanning/optical-map bridge; proband-only reflex). See `../lixiviant_request.json`.
- `sequence.paralog-molecule-support.v1` (version `1`): `paralog_panel_support` mode on 30 uniformly sampled primary GenBank molecules across `HG01960 mat` (`B1`, `B2`) + `HG03583 hap2` (`SMN2`) at `150 bp`, `300 bp`, `1 kb`, `5 kb`, and `15 kb`, and on `HG01099 mat` (`A`, `SMN2`) at `150 bp`, `1 kb`, `5 kb`, and `15 kb`.
- `sequence.design-window-seeds.v1` (version `1`): `haplotype_window_panel` mode resolving exon-7 (`c.840`) to exon-8 (`c.*239`) cis phase (`728 bp`) and full gene-body haplotype phase from unlinked single-site short-read marginals.
- `sequence.alignment-uniform-phylogeny.v1` (version `1`): `jc_tkf91` mode on unaligned `350 bp` primary GenBank windows covering upstream (`8` loci) and downstream (`6` loci) informative regions.
- `phylo.sequence.jc.raw` (version `3`), `phylo.sequence.tn93.raw` (version `1`), and `phylo.network.dna.raw` (version `1`): unrooted split and Level-1 network analyses on primary GenBank HPRC release-2 copies and the four NCBI T2T great-ape `SMN` gene sequences across the whole gene (`27,926 bp`), upstream (`0–24,856 bp`), and downstream (`24,856–27,926 bp`).
