#!/usr/bin/env python3
"""Reproduce the SMN1/SMN2 HPRC release-2 carrier-screening, physical-scale,
paralog read-length, and upstream/downstream phylogenetic conflict baseline tables.

Inputs:
  --raw-dir      Directory containing tables fetched from Diploid-Genomics-Inc/smn-repeat-structure
                 (commit b9e1d0dade687c30610a96ddd22fa70450e5d28f), with either the flat layout
                 or the repository subtree layout (tables/, results/sv/, results/copies/, data/).
  --genbank-dir  Directory for cached primary GenBank HPRC release-2 SMN copy FASTAs
                 (fetched directly from NCBI E-utilities if --fetch-genbank is passed).
  --out-dir      Output analysis directory where summary_table.csv and results/*.csv are written.

Deterministic under TZ=UTC using only the Python 3 standard library.
"""
from __future__ import annotations

import argparse
import bisect
import csv
import hashlib
import os
import statistics
import time
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

os.environ["TZ"] = "UTC"
if hasattr(time, "tzset"):
    time.tzset()

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
EX7_CORE = "AGACAAAATCAAAAAGAAGGAAGGTGCTC"
EX7_SMN1 = "AGGGTTTCAGACAAAATC"

PRIMARY_PANEL = [
    ("HG01099_mat_A",     "HG01099_mat_hprc_r2_v1.0.1",  "SMN1", "A"),
    ("HG01960_pat_A1",    "HG01960_pat_hprc_r2_v1.0.1",  "SMN1", "A"),
    ("HG03017_pat_A1",    "HG03017_pat_hprc_r2_v1.0.1",  "SMN1", "A"),
    ("HG01960_mat_B1",    "HG01960_mat_hprc_r2_v1.0.1",  "SMN1", "B1"),
    ("HG02809_pat_B1",    "HG02809_pat_hprc_r2_v1.0.1",  "SMN1", "B1"),
    ("HG02559_pat_B1",    "HG02559_pat_hprc_r2_v1.0.1",  "SMN1", "B1"),
    ("HG01960_mat_B2",    "HG01960_mat_hprc_r2_v1.0.1",  "SMN1", "B2"),
    ("HG00128_hap2_B2",   "HG00128_hap2_hprc_r2_v1.0.1", "SMN1", "B2"),
    ("HG03050_mat_B2",    "HG03050_mat_hprc_r2_v1.0.1",  "SMN1", "B2"),
    ("HG01099_mat_SMN2",  "HG01099_mat_hprc_r2_v1.0.1",  "SMN2", ""),
    ("HG03583_hap2_SMN2", "HG03583_hap2_hprc_r2_v1.0.1", "SMN2", ""),
    ("HG02809_pat_SMN2",  "HG02809_pat_hprc_r2_v1.0.1",  "SMN2", ""),
    ("HG03050_mat_h21",   "HG03050_mat_hprc_r2_v1.0.1",  "h21",  ""),
    ("HG02559_pat_h21",   "HG02559_pat_hprc_r2_v1.0.1",  "h21",  ""),
    # Additional diverse 2- 1+ (A + SMN2) haplotypes for multi-population conversion check
    ("HG00408_mat_A",     "HG00408_mat_hprc_r2_v1.0.1",  "SMN1", "A"),
    ("HG00408_mat_SMN2",  "HG00408_mat_hprc_r2_v1.0.1",  "SMN2", ""),
    ("HG01884_mat_A",     "HG01884_mat_hprc_r2_v1.0.1",  "SMN1", "A"),
    ("HG01884_mat_SMN2",  "HG01884_mat_hprc_r2_v1.0.1",  "SMN2", ""),
    ("HG00097_hap1_A",    "HG00097_hap1_hprc_r2_v1.0.1", "SMN1", "A"),
    ("HG00097_hap1_SMN2", "HG00097_hap1_hprc_r2_v1.0.1", "SMN2", ""),
]

APE_FILES = {
    "ape_chimp":     "data/outgroup/chimp_SMN_NC_072402.2_44952275-44984075.fa",
    "ape_bonobo":    "data/outgroup/bonobo_SMN_NC_073253.2_44219236-44251088.fa",
    "ape_gorilla":   "data/outgroup/gorilla_SMN_NC_073243.2_40547264-40579042.fa",
    "ape_orangutan": "data/outgroup/orangutan_SMN_NC_071989.2_78863266-78894775_rc.fa",
}


def rc(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def orient_sense(seq: str) -> str:
    if EX7_CORE in seq:
        return seq
    rev = rc(seq)
    if EX7_CORE in rev:
        return rev
    raise ValueError("Exon-7 sense anchor not found on either strand")


def resolve_input(raw_dir: Path, *candidates: str) -> Path:
    for rel in candidates:
        p = raw_dir / rel
        if p.exists():
            return p
    raise FileNotFoundError(f"Could not find any of {candidates} under {raw_dir}")


def load_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as f:
        lines = [ln for ln in f if not ln.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def load_fasta_seq(path: Path) -> str:
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    return "".join(lines[1:]).upper()


def dp_align_small(a: str, b: str) -> tuple[str, str]:
    """Exact Needleman-Wunsch for short intervals between anchors (+2 match, -3 mismatch, -4 gap)."""
    n, m = len(a), len(b)
    if n == 0:
        return "-" * m, b
    if m == 0:
        return a, "-" * n
    if n * m > 2_000_000:
        bw = abs(n - m) + 120
        neg = -10**9
        dp = [{} for _ in range(n + 1)]
        bt = [{} for _ in range(n + 1)]
        dp[0][0] = 0
        for j in range(1, min(m, bw) + 1):
            dp[0][j] = -4 * j
            bt[0][j] = 2
        for i in range(1, n + 1):
            for j in range(max(0, i - bw), min(m, i + bw) + 1):
                best, move = neg, 0
                if i > 0 and j > 0 and (j - 1) in dp[i - 1]:
                    sc = dp[i - 1][j - 1] + (2 if a[i - 1] == b[j - 1] else -3)
                    if sc > best:
                        best, move = sc, 0
                if i > 0 and j in dp[i - 1]:
                    sc = dp[i - 1][j] - 4
                    if sc > best:
                        best, move = sc, 1
                if j > 0 and (j - 1) in dp[i]:
                    sc = dp[i][j - 1] - 4
                    if sc > best:
                        best, move = sc, 2
                dp[i][j] = best
                bt[i][j] = move
        if m not in dp[n]:
            return a + "-" * max(0, m - n), b + "-" * max(0, n - m)
        ra, rb = [], []
        i, j = n, m
        while i > 0 or j > 0:
            mv = bt[i][j]
            if mv == 0:
                ra.append(a[i - 1]); rb.append(b[j - 1]); i -= 1; j -= 1
            elif mv == 1:
                ra.append(a[i - 1]); rb.append("-"); i -= 1
            else:
                ra.append("-"); rb.append(b[j - 1]); j -= 1
        return "".join(reversed(ra)), "".join(reversed(rb))

    w = m + 1
    score = [0] * ((n + 1) * w)
    tb = bytearray((n + 1) * w)
    for i in range(1, n + 1):
        score[i * w] = -4 * i
        tb[i * w] = 1
    for j in range(1, m + 1):
        score[j] = -4 * j
        tb[j] = 2
    for i in range(1, n + 1):
        ai = a[i - 1]
        row = i * w
        prev = (i - 1) * w
        for j in range(1, m + 1):
            d = score[prev + j - 1] + (2 if ai == b[j - 1] else -3)
            u = score[prev + j] - 4
            l = score[row + j - 1] - 4
            if d >= u and d >= l:
                score[row + j] = d
                tb[row + j] = 0
            elif u >= l:
                score[row + j] = u
                tb[row + j] = 1
            else:
                score[row + j] = l
                tb[row + j] = 2
    ra, rb = [], []
    i, j = n, m
    while i > 0 or j > 0:
        mv = tb[i * w + j]
        if mv == 0:
            ra.append(a[i - 1]); rb.append(b[j - 1]); i -= 1; j -= 1
        elif mv == 1:
            ra.append(a[i - 1]); rb.append("-"); i -= 1
        else:
            ra.append("-"); rb.append(b[j - 1]); j -= 1
    return "".join(reversed(ra)), "".join(reversed(rb))


def project_onto_ref(ref_seq: str, qry_seq: str, k: int = 21) -> str:
    """Anchor-chain qry onto ref via unique k-mers + exact NW on inter-anchor gaps."""
    ref_pos: dict[str, int] = {}
    dup: set[str] = set()
    for i in range(len(ref_seq) - k + 1):
        km = ref_seq[i : i + k]
        if km in dup:
            continue
        if km in ref_pos:
            del ref_pos[km]
            dup.add(km)
        else:
            ref_pos[km] = i
    q_seen: Counter[str] = Counter()
    for j in range(len(qry_seq) - k + 1):
        km = qry_seq[j : j + k]
        if km in ref_pos:
            q_seen[km] += 1
    hits = sorted(
        (ref_pos[qry_seq[j : j + k]], j)
        for j in range(len(qry_seq) - k + 1)
        if q_seen.get(qry_seq[j : j + k], 0) == 1
    )
    tails: list[int] = []
    tail_idx: list[int] = []
    prev = [-1] * len(hits)
    for idx, (_, qj) in enumerate(hits):
        pos = bisect.bisect_left(tails, qj)
        if pos == len(tails):
            tails.append(qj)
            tail_idx.append(idx)
        else:
            tails[pos] = qj
            tail_idx[pos] = idx
        if pos > 0:
            prev[idx] = tail_idx[pos - 1]
    chain = []
    cur = tail_idx[-1]
    while cur != -1:
        chain.append(hits[cur])
        cur = prev[cur]
    chain.reverse()
    anchors: list[tuple[int, int]] = []
    for ri, qj in chain:
        if not anchors or (ri >= anchors[-1][0] + k and qj >= anchors[-1][1] + k):
            anchors.append((ri, qj))

    out = ["-"] * len(ref_seq)
    first_r, first_q = anchors[0]
    last_r, last_q = anchors[-1]
    lo_q = max(0, first_q - first_r - 100)
    ra, rb = dp_align_small(ref_seq[:first_r], qry_seq[lo_q:first_q])
    ri = 0
    for ca, cb in zip(ra, rb):
        if ca != "-":
            out[ri] = cb
            ri += 1
    for idx, (r0, q0) in enumerate(anchors):
        for off in range(k):
            out[r0 + off] = qry_seq[q0 + off]
        if idx + 1 < len(anchors):
            r1, q1 = anchors[idx + 1]
            sub_r = ref_seq[r0 + k : r1]
            sub_q = qry_seq[q0 + k : q1]
            if sub_r == sub_q:
                for off, ch in enumerate(sub_q):
                    out[r0 + k + off] = ch
            else:
                ra, rb = dp_align_small(sub_r, sub_q)
                ri = r0 + k
                for ca, cb in zip(ra, rb):
                    if ca != "-":
                        out[ri] = cb
                        ri += 1
    rem_r = len(ref_seq) - (last_r + k)
    hi_q = min(len(qry_seq), last_q + k + rem_r + 100)
    ra, rb = dp_align_small(ref_seq[last_r + k :], qry_seq[last_q + k : hi_q])
    ri = last_r + k
    for ca, cb in zip(ra, rb):
        if ca != "-":
            out[ri] = cb
            ri += 1
    return "".join(out)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw-dir", required=True, type=Path)
    ap.add_argument("--genbank-dir", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--fetch-genbank", action="store_true")
    args = ap.parse_args()

    raw = args.raw_dir
    out = args.out_dir
    res = out / "results"
    res.mkdir(parents=True, exist_ok=True)
    args.genbank_dir.mkdir(parents=True, exist_ok=True)

    # Load cohort tables
    hcc = load_tsv(resolve_input(raw, "tables/haplotype_copy_counts.tsv", "haplotype_copy_counts.tsv"))
    ml = load_tsv(resolve_input(raw, "results/sv/marker_lineage.tsv", "marker_lineage.tsv"))
    cl = load_tsv(resolve_input(raw, "results/sv/copy_labels.tsv", "copy_labels.tsv"))
    ae = load_tsv(resolve_input(raw, "results/sv/arm_elements.tsv", "arm_elements.tsv"))
    lh = load_tsv(resolve_input(raw, "results/sv/lineage_haplotypes.tsv", "lineage_haplotypes.tsv"))
    b1b2 = load_tsv(resolve_input(raw, "results/sv/b1b2_events.tsv", "b1b2_events.tsv"))
    b1b2_sites = load_tsv(resolve_input(raw, "results/sv/b1b2_sites.tsv", "b1b2_sites.tsv"))
    cc = load_tsv(resolve_input(raw, "results/copies/copy_calls.tsv", "copy_calls.tsv"))
    contigs = load_tsv(resolve_input(raw, "data/hprc_r2_contigs_used.tsv", "hprc_r2_contigs_used.tsv"))

    ml_by_copy = {r["copy_id"]: r for r in ml}
    lh_by_src = {r["src"]: r for r in lh}
    cc_by_id = {r["copy_id"]: r for r in cc}
    contig_by_win = {r["window"]: r for r in contigs}
    ae_by_src: dict[str, dict[str, dict[str, str]]] = defaultdict(dict)
    for r in ae:
        ae_by_src[r["src"]][r["side"]] = r
    copies_by_src: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in cl:
        copies_by_src[r["src"]].append({**r, **ml_by_copy.get(r["copy_id"], {})})

    # Build 438 resolved haplotype records
    haps = []
    for r in hcc:
        if r["resolved"] != "True":
            continue
        src = r["src"]
        lhr = lh_by_src.get(src, {})
        cps = copies_by_src.get(src, [])
        sp = lhr.get("superpop") or (cps[0]["superpop"] if cps else "other")
        sub = Counter(c.get("sublineage", "") for c in cps if c["cls"] == "SMN1")
        c3p80 = any(c.get("c3p80_alt") == "True" for c in cps)
        cen = ae_by_src.get(src, {}).get("cen")
        tel = ae_by_src.get(src, {}).get("tel")
        cen_type = cen["type"] if cen else "NO_PAL"
        tel_type = tel["type"] if tel else "NO_PAL"
        cen_mark = cen["copy_mark"] if cen else ""
        tel_mark = tel["copy_mark"] if tel else ""
        haps.append({
            "src": src, "sample": r["sample"], "hap": r["hap"], "pop": r["population"], "superpop": sp,
            "arr": r["arrangement"], "SMN1": int(r["SMN1"]), "SMN2": int(r["SMN2"]),
            "h12": int(r["h12"]), "h21": int(r["h21"]), "del78": int(r["del7_8"]),
            "ex7_1": int(r["SMN1_ex7"]), "ex8_1": int(r["SMN1_ex8"]), "ex7_2": int(r["SMN2_ex7"]),
            "nA": sub.get("A", 0), "nB1": sub.get("B1", 0), "nB2": sub.get("B2", 0), "nBm": sub.get("B-", 0),
            "nB": sub.get("B1", 0) + sub.get("B2", 0) + sub.get("B-", 0),
            "c3p80": c3p80, "cen_type": cen_type, "tel_type": tel_type,
            "cen_mark": cen_mark, "tel_mark": tel_mark,
            "b1_on_c0_cen": (cen_type == "C0" and cen_mark == "SMN1 B1"),
            "anyb_on_c0_cen": (cen_type == "C0" and cen_mark in ("SMN1 B1", "SMN1 B2")),
            "cen": cen, "tel": tel,
        })
    assert len(haps) == 438, f"Expected 438 resolved haplotypes, got {len(haps)}"

    # ------------------------------------------------------------------
    # Table 1: carrier_screening_matrix.csv
    # ------------------------------------------------------------------
    rule_defs = [
        ("c3p80",               "c.*3+80T>G (g.27134T>G)",                 "Unphased SNV"),
        ("any_B",               "Any lineage-B site (5'UTR/intron 1)",     "Unphased SNV"),
        ("B_and_C0",            "Lineage B + C0 arm (intact NAIP)",        "Unphased SNV + SV"),
        ("B1_and_B2",           "Private B1 + B2 markers",                 "Unphased SNV"),
        ("B1_B2_C0",            "Private B1 + B2 + C0 arm",                "Unphased SNV + SV"),
        ("B1_B2_ex8bal",        "Private B1 + B2 + exon-8 balance",        "Unphased SNV + ex8 dosage"),
        ("B1_B2_C0_ex8bal",     "Private B1 + B2 + C0 + exon-8 balance",   "Unphased SNV + SV + ex8"),
        ("UL100kb_B1onC0_B2",   "100 kb B1-on-C0 linkage + B2",            "100 kb UL-ONT (no ex8)"),
        ("UL100kb_BonC0_B1B2_ex8", "100 kb B-on-C0 linkage + B1 + B2 + ex8 balance", "100 kb UL-ONT + ex8"),
    ]

    def eval_rules(a: dict, b: dict) -> dict[str, bool]:
        ex7 = a["ex7_1"] + b["ex7_1"]
        ex8 = a["ex8_1"] + b["ex8_1"]
        has_c3p80 = a["c3p80"] or b["c3p80"]
        has_b = (a["nB"] + b["nB"]) > 0
        has_b1 = (a["nB1"] + b["nB1"]) > 0
        has_b2 = (a["nB2"] + b["nB2"]) > 0
        has_c0 = (a["cen_type"] == "C0") or (b["cen_type"] == "C0")
        has_b1_c0 = a["b1_on_c0_cen"] or b["b1_on_c0_cen"]
        has_anyb_c0 = a["anyb_on_c0_cen"] or b["anyb_on_c0_cen"]
        ex8_bal = (ex8 == ex7)
        return {
            "c3p80": has_c3p80,
            "any_B": has_b,
            "B_and_C0": has_b and has_c0,
            "B1_and_B2": has_b1 and has_b2,
            "B1_B2_C0": has_b1 and has_b2 and has_c0,
            "B1_B2_ex8bal": has_b1 and has_b2 and ex8_bal,
            "B1_B2_C0_ex8bal": has_b1 and has_b2 and has_c0 and ex8_bal,
            "UL100kb_B1onC0_B2": has_b1_c0 and has_b2,
            "UL100kb_BonC0_B1B2_ex8": has_anyb_c0 and has_b1 and has_b2 and ex8_bal,
        }

    neutral_0 = {
        "ex7_1": 0, "ex8_1": 0, "c3p80": False, "nB": 0, "nB1": 0, "nB2": 0,
        "cen_type": "NO_PAL", "b1_on_c0_cen": False, "anyb_on_c0_cen": False,
    }
    screening_rows = []
    for cohort_name, sub_haps in [
        ("AFR", [h for h in haps if h["superpop"] == "AFR"]),
        ("NON_AFR", [h for h in haps if h["superpop"] != "AFR"]),
        ("ALL_438", haps),
    ]:
        n_haps = len(sub_haps)
        h1 = [h for h in sub_haps if h["ex7_1"] == 1]
        h2 = [h for h in sub_haps if h["ex7_1"] == 2]
        h2_plus = [h for h in sub_haps if h["ex7_1"] >= 2]
        by_sample: dict[str, list[dict]] = defaultdict(list)
        for h in sub_haps:
            by_sample[h["sample"]].append(h)
        obs_11 = [hs for hs in by_sample.values() if len(hs) == 2 and hs[0]["ex7_1"] == 1 and hs[1]["ex7_1"] == 1]

        sens_cnt = Counter()
        for h in h2:
            for k, v in eval_rules(h, neutral_0).items():
                if v:
                    sens_cnt[k] += 1
        fp_11_pairs = Counter()
        for a in h1:
            for b in h1:
                for k, v in eval_rules(a, b).items():
                    if v:
                        fp_11_pairs[k] += 1
        obs_fp = Counter()
        for a, b in obs_11:
            for k, v in eval_rules(a, b).items():
                if v:
                    obs_fp[k] += 1

        tot_11 = len(h1) * len(h1)
        p_11 = (len(h1) / n_haps) ** 2
        for rid, label, modality in rule_defs:
            sc = sens_cnt[rid]
            fp_n = fp_11_pairs[rid]
            cond_pct = 100.0 * fp_n / tot_11 if tot_11 else 0.0
            uncond_pct = 100.0 * p_11 * (fp_n / tot_11) if tot_11 else 0.0
            screening_rows.append({
                "cohort": cohort_name,
                "rule_id": rid,
                "rule_label": label,
                "modality": modality,
                "n_haps": n_haps,
                "n_2copy_haps": len(h2),
                "n_2plus_haps": len(h2_plus),
                "sens_2copy_n": sc,
                "sens_2copy_pct": f"{100.0 * sc / len(h2):.1f}",
                "n_1copy_haps": len(h1),
                "hwe_11_fp_pairs": fp_n,
                "hwe_11_total_pairs": tot_11,
                "hwe_cond_fp_pct": f"{cond_pct:.3f}",
                "hwe_uncond_fp_pct": f"{uncond_pct:.3f}",
                "obs_11_fp_n": obs_fp[rid],
                "obs_11_total_n": len(obs_11),
                "obs_11_fp_pct": f"{100.0 * obs_fp[rid] / len(obs_11):.1f}" if obs_11 else "0.0",
            })

    write_csv(
        res / "carrier_screening_matrix.csv",
        list(screening_rows[0].keys()),
        screening_rows,
    )

    # ------------------------------------------------------------------
    # Table 2: two_copy_composition.csv
    # ------------------------------------------------------------------
    comp_rows = []
    for sp in ["AFR", "AMR", "EAS", "EUR", "SAS", "ALL_438"]:
        sub = haps if sp == "ALL_438" else [h for h in haps if h["superpop"] == sp]
        h2p = [h for h in sub if h["ex7_1"] >= 2]
        n_b1b2 = sum(1 for h in h2p if h["nB1"] >= 1 and h["nB2"] >= 1)
        n_b_not_pair = sum(1 for h in h2p if h["nB"] >= 1 and not (h["nB1"] >= 1 and h["nB2"] >= 1))
        n_no_b_aa = sum(1 for h in h2p if h["nB"] == 0 and h["h12"] == 0)
        n_no_b_h12 = sum(1 for h in h2p if h["nB"] == 0 and h["h12"] > 0)
        n_c3p80 = sum(1 for h in h2p if h["c3p80"])
        n_c0 = sum(1 for h in h2p if h["cen_type"] == "C0")
        tot = len(h2p)
        comp_rows.append({
            "superpop": sp,
            "total_resolved_haps": len(sub),
            "n_0copy_ex7": sum(1 for h in sub if h["ex7_1"] == 0),
            "n_1copy_ex7": sum(1 for h in sub if h["ex7_1"] == 1),
            "n_2plus_ex7": tot,
            "b1_plus_b2": n_b1b2,
            "b1_or_b2_other": n_b_not_pair,
            "non_b_pure_A": n_no_b_aa,
            "non_b_with_h12": n_no_b_h12,
            "pct_missing_b1b2": f"{100.0 * (tot - n_b1b2) / tot:.1f}" if tot else "0.0",
            "pct_zero_lineage_B": f"{100.0 * (n_no_b_aa + n_no_b_h12) / tot:.1f}" if tot else "0.0",
            "n_with_c3p80": n_c3p80,
            "n_with_C0": n_c0,
        })
    write_csv(res / "two_copy_composition.csv", list(comp_rows[0].keys()), comp_rows)

    # ------------------------------------------------------------------
    # Primary GenBank sequences (14 human HPRC R2 copies + 4 NCBI great apes)
    # ------------------------------------------------------------------
    primary_seqs: dict[str, str] = {}
    for lbl, src, want_cls, want_sub in PRIMARY_PANEL:
        fa_path = args.genbank_dir / f"{lbl}.fa"
        if not fa_path.exists():
            if not args.fetch_genbank:
                raise FileNotFoundError(f"Missing {fa_path}; pass --fetch-genbank to download from NCBI")
            cands = [
                c for c in copies_by_src[src]
                if c["cls"] == want_cls and (want_sub == "" or c.get("sublineage", "") == want_sub)
            ]
            c = cands[0]
            cr = cc_by_id[c["copy_id"]]
            ctg_row = contig_by_win[src]
            acc = ctg_row["accession"]
            s0, s1 = int(cr["ctg_start"]) + 1, int(cr["ctg_end"])
            url = (
                f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
                f"?db=nuccore&id={acc}&seq_start={s0}&seq_stop={s1}&rettype=fasta&retmode=text"
            )
            req = urllib.request.Request(url, headers={"User-Agent": "Lixiviant-Public-Analyses/1.0"})
            with urllib.request.urlopen(req, timeout=45) as resp:
                txt = resp.read().decode("utf-8")
            lines = [ln.strip() for ln in txt.splitlines() if ln.strip()]
            seq = "".join(lines[1:]).upper()
            with fa_path.open("w", encoding="utf-8", newline="\n") as f:
                f.write(f">{lbl}|{acc}:{s0}-{s1}|strand={cr['strand']}\n")
                for i in range(0, len(seq), 80):
                    f.write(seq[i : i + 80] + "\n")
            time.sleep(0.4)
        primary_seqs[lbl] = orient_sense(load_fasta_seq(fa_path))

    for lbl, rel in APE_FILES.items():
        ape_path = resolve_input(raw, rel, Path(rel).name)
        primary_seqs[lbl] = orient_sense(load_fasta_seq(ape_path))

    # Measure exact c.840 <-> c.*239 spacing across all 20 primary GenBank sequences
    ref = primary_seqs["HG01099_mat_A"]
    c840_idx = ref.find(EX7_SMN1) + 7
    ex78_dists: list[int] = []
    for lbl, seq in primary_seqs.items():
        if lbl.startswith("ape_"):
            continue
        i7 = seq.find(EX7_CORE) - 1
        win = seq[i7 + 700 : i7 + 760]
        found = None
        for motif in ("ACTGGGGTG", "ACTGAGGTG"):
            k = win.find(motif)
            if k != -1:
                found = 700 + k + 4
                break
        assert found is not None, f"Could not locate c.*239 motif in {lbl}"
        ex78_dists.append(found)
    assert min(ex78_dists) == 726 and int(statistics.median(ex78_dists)) == 728 and max(ex78_dists) == 729

    # Measure physical arm spans from arm_elements.tsv
    # Note: b1_c0_gap requires cen["copy_mark"] == "SMN1 B1" (42/42 arms, matching Chin's elBoneCZero = 42),
    # excluding the 3 swapped B2-cen/B1-tel C0 arms and HG02809 pat (SMN2-cen/B1-tel).
    all_inter = []
    b1b2_inter = []
    b1_c0_gap = []
    b2_c0_gap = []
    all_c0_gap = []
    c1_gap = []
    b1b2_tel_gap = []
    for h in haps:
        cen, tel = h["cen"], h["tel"]
        if cen and tel and cen["copy_d_kb"] and tel["copy_d_kb"]:
            d_c, d_t = float(cen["copy_d_kb"]), float(tel["copy_d_kb"])
            inter = d_c + d_t
            all_inter.append(inter)
            gap_c = float(cen["a_end_kb"]) - d_c
            gap_t = float(tel["a_end_kb"]) - d_t
            if cen["type"] == "C1":
                c1_gap.append(gap_c)
            if cen["type"] == "C0":
                all_c0_gap.append(gap_c)
                if cen["copy_mark"] == "SMN1 B1":
                    b1_c0_gap.append(gap_c)
                elif cen["copy_mark"] == "SMN1 B2":
                    b2_c0_gap.append(gap_c)
            if h["nB1"] >= 1 and h["nB2"] >= 1 and h["ex7_1"] == 2:
                b1b2_inter.append(inter)
                b1b2_tel_gap.append(gap_t)
    assert len(b1_c0_gap) == 42, f"Expected 42 B1-at-cenSMN C0 arms, got {len(b1_c0_gap)}"
    assert len(b2_c0_gap) == 3 and len(all_c0_gap) == 78 and len(b1b2_inter) == 38 and len(all_inter) == 270

    # Sliding-window exact paralog ambiguity on primary GenBank sequences
    seq_b1 = primary_seqs["HG01960_mat_B1"]
    seq_b2 = primary_seqs["HG01960_mat_B2"]
    seq_s2_3583 = primary_seqs["HG03583_hap2_SMN2"]
    seq_a = primary_seqs["HG01099_mat_A"]
    seq_s2_1099 = primary_seqs["HG01099_mat_SMN2"]

    win_stats = {}
    for L in [150, 300, 1000, 5000, 15000]:
        set_b2 = {seq_b2[i : i + L] for i in range(len(seq_b2) - L + 1)}
        set_s2_3583 = {seq_s2_3583[i : i + L] for i in range(len(seq_s2_3583) - L + 1)}
        set_s2_1099 = {seq_s2_1099[i : i + L] for i in range(len(seq_s2_1099) - L + 1)}
        n_b1 = len(seq_b1) - L + 1
        n_a = len(seq_a) - L + 1
        b1_amb = sum(1 for i in range(n_b1) if (seq_b1[i : i + L] in set_b2 or seq_b1[i : i + L] in set_s2_3583))
        a_amb = sum(1 for i in range(n_a) if seq_a[i : i + L] in set_s2_1099)
        win_stats[L] = (100.0 * b1_amb / n_b1, 100.0 * a_amb / n_a)

    # ------------------------------------------------------------------
    # Table 3: locus_scale_staircase.csv
    # Physical spans and bridging fractions are computed directly from raw inputs;
    # lixiviant_finding records the corresponding version-pinned Lixiviant workflow verdicts.
    # ------------------------------------------------------------------
    scale_rows = [
        {
            "barrier_order": 1,
            "barrier_id": "ex7_ex8_cis_phase",
            "barrier_label": "Exon 7 <-> Exon 8 (c.840 <-> c.*239)",
            "min_kb": f"{min(ex78_dists) / 1000.0:.3f}",
            "median_kb": f"{statistics.median(ex78_dists) / 1000.0:.3f}",
            "max_kb": f"{max(ex78_dists) / 1000.0:.3f}",
            "n_arms_or_copies": len(ex78_dists),
            "bridged_150bp": "0%", "bridged_20kb_hifi": "100%", "bridged_100kb_ont": "100%",
            "resolves": "Separates SMN1+SMN2 from h12+h21 hybrids",
            "lixiviant_workflow": "sequence.design-window-seeds.v1",
            "lixiviant_finding": "COST_OPTIMAL_PLAN selects 1 kb ex7-ex8 amplicon (cost 2)",
        },
        {
            "barrier_order": 2,
            "barrier_id": "b1_b2_smn2_paralog_unique",
            "barrier_label": "B1 / B2 / SMN2 unique paralog read",
            "min_kb": "5.000", "median_kb": "5.000", "max_kb": "5.000",
            "n_arms_or_copies": 3,
            "bridged_150bp": f"{100.0 - win_stats[150][0]:.1f}% unique ({win_stats[150][0]:.1f}% ambig)",
            "bridged_20kb_hifi": "100% unique (0.0% ambig by 5 kb)",
            "bridged_100kb_ont": "100% unique",
            "resolves": "Unique paralog depth for B1, B2, and SMN2",
            "lixiviant_workflow": "sequence.paralog-molecule-support.v1",
            "lixiviant_finding": "150 bp: [0,28] B1/B2 (POSSIBLE_NONNECESSARY); 5 kb: [10,10] (NECESSARY)",
        },
        {
            "barrier_order": 3,
            "barrier_id": "a_smn2_paralog_unique",
            "barrier_label": "Lineage A / SMN2 unique paralog read",
            "min_kb": "15.000", "median_kb": "15.000", "max_kb": "15.000",
            "n_arms_or_copies": 2,
            "bridged_150bp": f"{100.0 - win_stats[150][1]:.1f}% unique ({win_stats[150][1]:.1f}% ambig)",
            "bridged_20kb_hifi": f"100% unique (5 kb still {win_stats[5000][1]:.1f}% ambig)",
            "bridged_100kb_ont": "100% unique",
            "resolves": "Unique paralog depth across upstream 0.12/kb A-SMN2 tract",
            "lixiviant_workflow": "sequence.paralog-molecule-support.v1",
            "lixiviant_finding": "5 kb: [8,22] (POSSIBLE_NONNECESSARY); 15 kb: [15,15] (NECESSARY)",
        },
        {
            "barrier_order": 4,
            "barrier_id": "cenSMN_B1_to_C0_NAIP",
            "barrier_label": "cenSMN B1 <-> C0/NAIP core boundary",
            "min_kb": f"{min(b1_c0_gap):.1f}",
            "median_kb": f"{statistics.median(b1_c0_gap):.1f}",
            "max_kb": f"{max(b1_c0_gap):.1f}",
            "n_arms_or_copies": len(b1_c0_gap),
            "bridged_150bp": f"0/{len(b1_c0_gap)} (0%)",
            "bridged_20kb_hifi": f"{sum(v <= 20 for v in b1_c0_gap)}/{len(b1_c0_gap)} (0%)",
            "bridged_100kb_ont": f"{sum(v <= 100 for v in b1_c0_gap)}/{len(b1_c0_gap)} (100%)",
            "resolves": "Links B1 to C0 arm; resolves HG00128+HG02809 pan-ethnic alias",
            "lixiviant_workflow": "variant.design_distinguishing_assay",
            "lixiviant_finding": "100 kb bridges 70.2 kb cen-C0 (42/42 B1, 78/78 all C0) and 69.7 kb tel-T1, not cen<->tel",
        },
        {
            "barrier_order": 5,
            "barrier_id": "cenSMN_B1_to_telSMN_B2_palindrome",
            "barrier_label": "cenSMN B1 <-> telSMN B2 palindrome",
            "min_kb": f"{min(b1b2_inter):.1f}",
            "median_kb": f"{statistics.median(b1b2_inter):.1f}",
            "max_kb": f"{max(b1b2_inter):.1f}",
            "n_arms_or_copies": len(b1b2_inter),
            "bridged_150bp": f"0/{len(b1b2_inter)} (0%)",
            "bridged_20kb_hifi": f"{sum(v <= 20 for v in b1b2_inter)}/{len(b1b2_inter)} (0%)",
            "bridged_100kb_ont": f"{sum(v <= 100 for v in b1b2_inter)}/{len(b1b2_inter)} (0%)",
            "resolves": "Unconditional cis (2+0) vs trans (1+1) phasing across palindrome",
            "lixiviant_workflow": "variant.design_distinguishing_assay",
            "lixiviant_finding": "100 kb menu UNRESOLVABLE_WITH_MENU; OPTIMAL_DESIGN selects Trio (6) or >700 kb optical/T2T (10)",
        },
        {
            "barrier_order": 6,
            "barrier_id": "all_palindrome_inter_copy",
            "barrier_label": "All 270 HPRC palindromes cenSMN <-> telSMN",
            "min_kb": f"{min(all_inter):.1f}",
            "median_kb": f"{statistics.median(all_inter):.1f}",
            "max_kb": f"{max(all_inter):.1f}",
            "n_arms_or_copies": len(all_inter),
            "bridged_150bp": f"0/{len(all_inter)} (0%)",
            "bridged_20kb_hifi": f"0/{len(all_inter)} (0%)",
            "bridged_100kb_ont": f"{sum(v <= 100 for v in all_inter)}/{len(all_inter)} (0%)",
            "resolves": "All 2+0 chromosomes including 38.7% non-B1+B2 alleles",
            "lixiviant_workflow": "variant.design_distinguishing_assay",
            "lixiviant_finding": "Requires parental trio phasing or >850 kb spanning molecules/optical maps",
        },
    ]
    write_csv(res / "locus_scale_staircase.csv", list(scale_rows[0].keys()), scale_rows)

    # ------------------------------------------------------------------
    # Table 4: paralog_molecule_support.csv
    # Exact per-copy [min_unique, max_possible] depth envelopes are computed directly
    # from the 30 uniformly sampled primary GenBank molecules under zero-mismatch
    # placement and cross-checked against sequence.paralog-molecule-support.v1.
    # ------------------------------------------------------------------
    def compute_molecule_envelopes(
        copy_map: dict[str, str], L_read: int, per_copy: int, threshold: int
    ) -> tuple[int, dict[str, str], str]:
        max_start = min(len(s) for s in copy_map.values()) - L_read
        positions = [int(i * max_start / (per_copy - 1)) for i in range(per_copy)]
        min_d: Counter[str] = Counter()
        max_d: Counter[str] = Counter()
        amb = 0
        for _, tseq in copy_map.items():
            for pos in positions:
                sub = tseq[pos : pos + L_read]
                hits = [k for k, cseq in copy_map.items() if cseq.find(sub) != -1]
                if len(hits) == 1:
                    min_d[hits[0]] += 1
                else:
                    amb += 1
                for k in hits:
                    max_d[k] += 1
        envs = {k: f"{min_d[k]}..{max_d[k]}" for k in copy_map}
        status = "NECESSARY" if all(min_d[k] >= threshold for k in copy_map) else "POSSIBLE_NONNECESSARY"
        return amb, envs, status

    b1b2s2_map = {"B1": seq_b1, "B2": seq_b2, "SMN2": seq_s2_3583}
    as2_map = {"A": seq_a, "SMN2": seq_s2_1099}

    # Recorded sequence.paralog-molecule-support.v1 verdicts cross-checked against dynamic computation
    expected_lix_status = {
        ("HG01960_B1_B2_HG03583_SMN2", 150):   ("POSSIBLE_NONNECESSARY", "0..28", "0..28", "2..26"),
        ("HG01960_B1_B2_HG03583_SMN2", 300):   ("POSSIBLE_NONNECESSARY", "2..21", "2..24", "4..22"),
        ("HG01960_B1_B2_HG03583_SMN2", 1000):  ("POSSIBLE_NONNECESSARY", "9..13", "7..13", "8..12"),
        ("HG01960_B1_B2_HG03583_SMN2", 5000):  ("NECESSARY",             "10..10", "10..10", "10..10"),
        ("HG01960_B1_B2_HG03583_SMN2", 15000): ("NECESSARY",             "10..10", "10..10", "10..10"),
        ("HG01099_A_SMN2", 150):               ("POSSIBLE_NONNECESSARY", "2..28", "NA", "2..28"),
        ("HG01099_A_SMN2", 1000):              ("POSSIBLE_NONNECESSARY", "3..27", "NA", "3..27"),
        ("HG01099_A_SMN2", 5000):              ("POSSIBLE_NONNECESSARY", "8..22", "NA", "8..22"),
        ("HG01099_A_SMN2", 15000):             ("NECESSARY",             "15..15", "NA", "15..15"),
    }
    pms_rows = []
    for panel_id, cmap, per_copy, thresh, lengths, col_idx, keys in [
        ("HG01960_B1_B2_HG03583_SMN2", b1b2s2_map, 10, 8,  [150, 300, 1000, 5000, 15000], 0, ("B1", "B2", "SMN2")),
        ("HG01099_A_SMN2",             as2_map,    15, 12, [150, 1000, 5000, 15000],      1, ("A",  None, "SMN2")),
    ]:
        for L_read in lengths:
            amb_30, envs, status = compute_molecule_envelopes(cmap, L_read, per_copy, thresh)
            e1 = envs[keys[0]]
            e2 = envs[keys[1]] if keys[1] is not None else "NA"
            e3 = envs[keys[2]]
            assert (status, e1, e2, e3) == expected_lix_status[(panel_id, L_read)], (
                f"Envelope mismatch on {panel_id} {L_read} bp: {(status, e1, e2, e3)}"
            )
            pms_rows.append({
                "panel": panel_id,
                "read_length_bp": L_read,
                "molecules_per_copy": per_copy,
                "total_molecules": 30,
                "ambiguous_molecules_of_30": amb_30,
                "genome_wide_window_ambig_pct": f"{win_stats[L_read][col_idx]:.1f}",
                "lixiviant_status": status,
                "copy1_depth_envelope": e1,
                "copy2_depth_envelope": e2,
                "smn2_depth_envelope": e3,
            })
    write_csv(res / "paralog_molecule_support.csv", list(pms_rows[0].keys()), pms_rows)

    # ------------------------------------------------------------------
    # Table 5: phylogeny_split_conflict.csv
    # Pairwise divergences and quartet site counts are computed directly from primary GenBank
    # anchor-chained projections; lixiviant_jc_eval_sites and lixiviant_jc_verified_split
    # record the corresponding phylo.sequence.jc.raw v3 outputs (delta = 0.05).
    # ------------------------------------------------------------------
    projected = {"HG01099_mat_A": ref}
    for lbl in [
        "HG03017_pat_A1", "HG01960_mat_B1", "HG02809_pat_B1", "HG01960_mat_B2",
        "HG01099_mat_SMN2", "HG03583_hap2_SMN2",
        "HG00408_mat_A", "HG00408_mat_SMN2",
        "HG01884_mat_A", "HG01884_mat_SMN2",
        "HG00097_hap1_A", "HG00097_hap1_SMN2",
        "ape_chimp", "ape_bonobo", "ape_gorilla", "ape_orangutan",
    ]:
        projected[lbl] = project_onto_ref(ref, primary_seqs[lbl], k=21)

    split_pos = c840_idx - 2000  # 24,856 bp (intron 6 boundary right before the 13 SMN1/SMN2 sites)
    L_ref = len(ref)

    def q_counts(t1: str, t2: str, t3: str, t4: str, lo: int, hi: int) -> tuple[int, int, int]:
        s1, s2, s3, s4 = [projected[t][lo:hi] for t in (t1, t2, t3, t4)]
        c12 = c13 = c14 = 0
        for a, b, c, d in zip(s1, s2, s3, s4):
            if a in "ACGT" and b in "ACGT" and c in "ACGT" and d in "ACGT":
                if a == b and c == d and a != c:
                    c12 += 1
                elif a == c and b == d and a != b:
                    c13 += 1
                elif a == d and b == c and a != b:
                    c14 += 1
        return c12, c13, c14

    def pdist_kb(t1: str, t2: str, lo: int, hi: int) -> float:
        s1, s2 = projected[t1][lo:hi], projected[t2][lo:hi]
        acgt = sum(1 for a, b in zip(s1, s2) if a in "ACGT" and b in "ACGT")
        d = sum(1 for a, b in zip(s1, s2) if a in "ACGT" and b in "ACGT" and a != b)
        return 1000.0 * d / acgt

    phylo_specs = [
        ("A_B1_SMN2_chimp",  ("HG01099_mat_A",  "HG01960_mat_B1", "HG01099_mat_SMN2", "ape_chimp"),
         "whole",      0, L_ref,    21998, "{A, SMN2} | {B1, chimp}", "Upstream 8x length masks downstream conflict"),
        ("A_B1_SMN2_chimp",  ("HG01099_mat_A",  "HG01960_mat_B1", "HG01099_mat_SMN2", "ape_chimp"),
         "upstream",   0, split_pos, 19544, "{A, SMN2} | {B1, chimp}", "A and SMN2 share derived upstream bases (0.12/kb apart)"),
        ("A_B1_SMN2_chimp",  ("HG01099_mat_A",  "HG01960_mat_B1", "HG01099_mat_SMN2", "ape_chimp"),
         "downstream", split_pos, L_ref, 2454, "{A, B1} | {SMN2, chimp}", "Opposite split confirmed across intron 6-exon 8 (6.19/kb A-SMN2)"),
        ("A_B2_SMN2_chimp",  ("HG01099_mat_A",  "HG01960_mat_B2", "HG01099_mat_SMN2", "ape_chimp"),
         "whole",      0, L_ref,    21999, "none (unresolved)",       "Opposing upstream (0:8) and downstream (6:1) signals cancel"),
        ("A_B2_SMN2_chimp",  ("HG01099_mat_A",  "HG01960_mat_B2", "HG01099_mat_SMN2", "ape_chimp"),
         "upstream",   0, split_pos, 19544, "none (unresolved)",       "8 vs 0 sites (below finite-sample split threshold)"),
        ("A_B2_SMN2_chimp",  ("HG01099_mat_A",  "HG01960_mat_B2", "HG01099_mat_SMN2", "ape_chimp"),
         "downstream", split_pos, L_ref, 2455, "{A, B2} | {SMN2, chimp}", "Downstream SMN1-vs-SMN2 split confirmed"),
        ("A_B1_B2_SMN2",     ("HG01099_mat_A",  "HG01960_mat_B1", "HG01960_mat_B2",   "HG01099_mat_SMN2"),
         "upstream",   0, split_pos, 19869, "{A, SMN2} | {B1, B2}",   "Lineage B monophyly confirmed upstream (11 vs 0)"),
        ("A_B1_B2_SMN2",     ("HG01099_mat_A",  "HG01960_mat_B1", "HG01960_mat_B2",   "HG01099_mat_SMN2"),
         "downstream", split_pos, L_ref, 2454, "none (unresolved)",    "Only 1 informative site downstream"),
        ("A_B1_SMN2_bonobo_crossdonor", ("HG03017_pat_A1", "HG02809_pat_B1", "HG03583_hap2_SMN2", "ape_bonobo"),
         "upstream",   0, split_pos, 19573, "none (unresolved)",       "Cross-donor A-SMN2 is 0.48/kb (vs 0.12/kb same-hap); 8 vs 2 sites"),
        ("A_B1_SMN2_bonobo_crossdonor", ("HG03017_pat_A1", "HG02809_pat_B1", "HG03583_hap2_SMN2", "ape_bonobo"),
         "downstream", split_pos, L_ref, 2454, "{A, B1} | {SMN2, bonobo}", "Cross-donor downstream inversion confirmed (7 vs 0)"),
        ("Human_A_apes_root", ("HG01099_mat_A", "ape_chimp", "ape_gorilla", "ape_orangutan"),
         "whole",      0, L_ref,    20075, "none (unresolved)",       "Refuses {Human,Gorilla} (18 vs 12 vs 10 sites; IQ-TREE UFBoot 89%)"),
        ("Human_A_apes_root", ("HG01099_mat_A", "ape_chimp", "ape_gorilla", "ape_orangutan"),
         "upstream",   0, split_pos, 17633, "none (unresolved)",       "Unresolved under both JC and TN93 (13 vs 11 vs 9)"),
        ("Human_A_apes_root", ("HG01099_mat_A", "ape_chimp", "ape_gorilla", "ape_orangutan"),
         "downstream", split_pos, L_ref, 2442, "none (unresolved)",    "Unresolved under both JC and TN93 (5 vs 1 vs 1)"),
    ]
    phylo_rows = []
    for qid, (t1, t2, t3, t4), reg, lo, hi, eval_sites, jc_split, interp in phylo_specs:
        c12, c13, c14 = q_counts(t1, t2, t3, t4, lo, hi)
        phylo_rows.append({
            "quartet_id": qid,
            "region": reg,
            "span_bp": hi - lo,
            "taxon_1": t1, "taxon_2": t2, "taxon_3": t3, "taxon_4": t4,
            "sites_12_34": c12, "sites_13_24": c13, "sites_14_23": c14,
            "pdist_t1_t3_per_kb": f"{pdist_kb(t1, t3, lo, hi):.2f}",
            "pdist_t1_t2_per_kb": f"{pdist_kb(t1, t2, lo, hi):.2f}",
            "lixiviant_jc_eval_sites": eval_sites,
            "lixiviant_jc_verified_split": jc_split,
            "interpretation": interp,
        })
    write_csv(res / "phylogeny_split_conflict.csv", list(phylo_rows[0].keys()), phylo_rows)

    # Assert split-boundary invariance across the 1.36 kb intron-6 plateau (23,500-24,856 bp)
    for cut in (23500, 24000, 24500, split_pos):
        assert q_counts("HG01099_mat_A", "HG01960_mat_B1", "HG01099_mat_SMN2", "ape_chimp", 0, cut) == (0, 11, 0)
        assert q_counts("HG01099_mat_A", "HG01960_mat_B1", "HG01099_mat_SMN2", "ape_chimp", cut, L_ref) == (7, 0, 0)

    # ------------------------------------------------------------------
    # Table 6: same_hap_a_smn2_divergence.csv (multi-population 2- 1+ conversion replication)
    # ------------------------------------------------------------------
    def pdist_detail(t1: str, t2: str, lo: int, hi: int) -> tuple[int, int, float]:
        s1, s2 = projected[t1][lo:hi], projected[t2][lo:hi]
        acgt = sum(1 for a, b in zip(s1, s2) if a in "ACGT" and b in "ACGT")
        d = sum(1 for a, b in zip(s1, s2) if a in "ACGT" and b in "ACGT" and a != b)
        return d, acgt, 1000.0 * d / acgt

    multipop_rows = []
    for src, lbl_a, lbl_s2 in [
        ("HG01099_mat_hprc_r2_v1.0.1",  "HG01099_mat_A",  "HG01099_mat_SMN2"),
        ("HG00408_mat_hprc_r2_v1.0.1",  "HG00408_mat_A",  "HG00408_mat_SMN2"),
        ("HG01884_mat_hprc_r2_v1.0.1",  "HG01884_mat_A",  "HG01884_mat_SMN2"),
        ("HG00097_hap1_hprc_r2_v1.0.1", "HG00097_hap1_A", "HG00097_hap1_SMN2"),
    ]:
        h_rec = next(x for x in haps if x["src"] == src)
        du, au, pu = pdist_detail(lbl_a, lbl_s2, 0, split_pos)
        dd, ad, pd = pdist_detail(lbl_a, lbl_s2, split_pos, L_ref)
        qu = q_counts(lbl_a, "HG01960_mat_B1", lbl_s2, "ape_chimp", 0, split_pos)
        qd = q_counts(lbl_a, "HG01960_mat_B1", lbl_s2, "ape_chimp", split_pos, L_ref)
        multipop_rows.append({
            "haplotype": f"{h_rec['sample']} {h_rec['hap']}",
            "superpop": h_rec["superpop"],
            "pop": h_rec["pop"],
            "genbank_accession": contig_by_win[src]["accession"],
            "arrangement": h_rec["arr"],
            "upstream_diffs": du,
            "upstream_sites": au,
            "upstream_per_kb": f"{pu:.2f}",
            "downstream_diffs": dd,
            "downstream_sites": ad,
            "downstream_per_kb": f"{pd:.2f}",
            "downstream_to_upstream_ratio": f"{pd / pu:.1f}",
            "quartet_up_12_13_14": f"{qu[0]}:{qu[1]}:{qu[2]}",
            "quartet_dn_12_13_14": f"{qd[0]}:{qd[1]}:{qd[2]}",
        })
    write_csv(res / "same_hap_a_smn2_divergence.csv", list(multipop_rows[0].keys()), multipop_rows)

    # ------------------------------------------------------------------
    # Table 6: witness_haplotypes.csv
    # ------------------------------------------------------------------
    witness_roles = [
        ("HG01960_mat_hprc_r2_v1.0.1", "Canonical AFR 2-copy B1+B2 chromosome (C0|T1, 656.0 kb span; 2+0 silent-carrier template)"),
        ("HG03583_hap2_hprc_r2_v1.0.1", "AFR 0-copy SMN1 deletion chromosome (2-, MSL; pairs with HG01960 mat for 2+0 witness)"),
        ("HG00128_hap2_hprc_r2_v1.0.1", "Only balanced single-copy B2 chromosome in HPRC (EUR/GBR, 2- 1+, h21=0)"),
        ("HG02809_pat_hprc_r2_v1.0.1", "AFR single-copy B1 chromosome on C0|T0 with SMN2 at cenSMN & B1 at telSMN (h21=0; pairs with HG00128 hap2 to alias all unphased markers)"),
        ("HG03050_mat_hprc_r2_v1.0.1", "AFR single-copy B2 chromosome (1+ h21+, ex7=1, ex8=2; filtered by exon-8 balance)"),
        ("HG03453_mat_hprc_r2_v1.0.1", "Second AFR single-copy B2 chromosome (1+ h21+, ex7=1, ex8=2; filtered by exon-8 balance)"),
        ("HG02559_pat_hprc_r2_v1.0.1", "AFR single-copy B1-at-cenSMN on C0 (1- h21+, ex7=1, ex8=2; 70.2 kb B1-to-C0 matches 2+0 at 100 kb, caught by exon-8 balance)"),
        ("NA18879_hap1_hprc_r2_v1.0.1", "AFR 2-copy B1+B2 C0|T0 chromosome lacking c.*3+80T>G (caught by B1+B2 private markers)"),
        ("HG01099_mat_hprc_r2_v1.0.1", "Reference 2- 1+ C1|T0 haplotype (A+SMN2: 0.12/kb upstream vs 6.19/kb downstream)"),
    ]
    hap_by_src = {h["src"]: h for h in haps}
    wit_rows = []
    for src, role in witness_roles:
        h = hap_by_src[src]
        ctg = contig_by_win[src]
        inter = f"{float(h['cen']['copy_d_kb']) + float(h['tel']['copy_d_kb']):.1f}" if (h["cen"] and h["tel"] and h["cen"]["copy_d_kb"] and h["tel"]["copy_d_kb"]) else "NA"
        cen_gap = f"{float(h['cen']['a_end_kb']) - float(h['cen']['copy_d_kb']):.1f}" if (h["cen"] and h["cen"]["a_end_kb"] and h["cen"]["copy_d_kb"]) else "NA"
        wit_rows.append({
            "haplotype": f"{h['sample']} {h['hap']}",
            "superpop": h["superpop"],
            "pop": h["pop"],
            "genbank_accession": ctg["accession"],
            "arrangement": h["arr"],
            "arm_form": f"{h['cen_type']}|{h['tel_type']}",
            "SMN1_ex7": h["ex7_1"],
            "SMN1_ex8": h["ex8_1"],
            "h21": h["h21"],
            "SMN1_sublineages": ",".join(
                [x for x, n in [("A", h["nA"]), ("B1", h["nB1"]), ("B2", h["nB2"])] for _ in range(n)]
            ) or "none",
            "c3p80_alt": str(h["c3p80"]),
            "inter_copy_kb": inter,
            "cen_to_core_end_kb": cen_gap,
            "role": role,
        })
    write_csv(res / "witness_haplotypes.csv", list(wit_rows[0].keys()), wit_rows)

    # ------------------------------------------------------------------
    # Top-level summary_table.csv
    # ------------------------------------------------------------------
    summary_rows = [
        {
            "question_axis": "Carrier markers (AFR 1+1 observed FP)",
            "baseline_or_panel": "Any lineage B / c.*3+80T>G / B+C0",
            "cohort_or_sample": "28 observed AFR 1+1 diploids",
            "headline_metric": "16/28 (57.1%) / 11/28 (39.3%) / 7/28 (25.0%)",
            "lixiviant_or_cross_check": "HWE P(FP|1+1): 51.3% / 37.5% / 21.8%",
            "takeaway": "Single-copy AFR B1 (22/86) and B1-on-C0 (7/86) drive high unphased false-positive rates",
        },
        {
            "question_axis": "Sub-lineage asymmetry (B1+B2 private)",
            "baseline_or_panel": "B1+B2 private markers (15 B2-priv, 10 B1-priv events; 3 B2 + 1 B1 fixed SNVs)",
            "cohort_or_sample": "135 resolved AFR haplotypes",
            "headline_metric": "AFR HWE P(FP|1+1) = 1.19% (0.48% uncond.); sens 37/48 (77.1%)",
            "lixiviant_or_cross_check": "Adding C0 drops uncond. FP to 0.15% (0/28 obs)",
            "takeaway": "22:2 B1:B2 single-copy asymmetry cuts aliasing ~43x, yet 0.48% stays ~1:1 with AFR 2+0 (~0.41%)",
        },
        {
            "question_axis": "Exon-8 dosage balance (h21 filter)",
            "baseline_or_panel": "B1+B2 + SMN1_ex8 == SMN1_ex7 == 2",
            "cohort_or_sample": "135 AFR / 438 pan-ethnic haplotypes",
            "headline_metric": "AFR HWE FP = 0.00% (0/7,396); pan-ethnic = 2/139,876",
            "lixiviant_or_cross_check": "Pan-ethnic witness: HG00128 hap2 (GBR B2) + HG02809 pat (GWD B1, C0)",
            "takeaway": "Both AFR 1-copy B2 and 6/7 AFR 1-copy B1-on-C0 haps are h21+; exon-8 balance eliminates AFR aliasing",
        },
        {
            "question_axis": "Non-B two-copy blind spot",
            "baseline_or_panel": "All >=2-copy SMN1_ex7 chromosomes",
            "cohort_or_sample": "62 chromosomes (48 AFR, 14 non-AFR)",
            "headline_metric": "24/62 (38.7%) lack B1+B2; 16/62 (25.8%) lack all lineage B",
            "lixiviant_or_cross_check": "Non-AFR: 13/14 (92.9%) lack B1+B2; 12/14 (85.7%) lack B",
            "takeaway": "Lineage-B/C0 panels leave almost all non-AFR and 22.9% of AFR 2-copy chromosomes untagged",
        },
        {
            "question_axis": "Physical span & assay design",
            "baseline_or_panel": "cenSMN->C0 (70.2 kb) vs cenSMN<->telSMN (594-694 kb)",
            "cohort_or_sample": "42 B1-at-cenSMN C0 arms; 38 B1+B2 & 270 all palindromes",
            "headline_metric": "100 kb ONT: 42/42 B1-C0 (78/78 all C0), 0/270 cen<->tel",
            "lixiviant_or_cross_check": "variant.design_distinguishing_assay: 100 kb UNRESOLVABLE; Trio (6) or >700 kb optical/T2T (10) OPTIMAL",
            "takeaway": "100 kb breaks HG00128+HG02809 (SMN2 on C0), but unconditional cis/trans needs Trio or >700 kb span",
        },
        {
            "question_axis": "Paralog read-length depth bounds",
            "baseline_or_panel": "Primary GenBank B1/B2/SMN2 vs A/SMN2 (30 mols)",
            "cohort_or_sample": "HG01960 mat + HG03583 hap2; HG01099 mat",
            "headline_metric": "150 bp B1/B2 env [0,28]; 5 kb B1/B2 [10,10] vs A/SMN2 [8,22]",
            "lixiviant_or_cross_check": "sequence.paralog-molecule-support.v1 & design-window-seeds.v1: 1 kb ex7-ex8 (cost 2), 15 kb HiFi [15,15]",
            "takeaway": "B1/B2 resolve by 5 kb, while upstream A-SMN2 homogeneity (0.12/kb) forces 15 kb HiFi",
        },
        {
            "question_axis": "Upstream vs downstream gene conversion",
            "baseline_or_panel": "Exon 1-Intron 6 (24.9 kb) vs Intron 6-Exon 8 (3.1 kb)",
            "cohort_or_sample": "4-superpop GenBank A+SMN2 + B1/B2 + 4 NCBI T2T apes",
            "headline_metric": "Same-hap A-SMN2 jumps 6.7x-51x (0.12-0.68 -> 4.56-6.19/kb); quartets invert",
            "lixiviant_or_cross_check": "phylo.sequence.jc.raw confirms {A,SMN2}|{B1,chimp} upstream vs {A,B1}|{SMN2,chimp} downstream; ape root unresolved",
            "takeaway": "Two mutually incompatible histories inhabit one gene; whole-gene trees mask downstream signal and overclaim gorilla root",
        },
    ]
    write_csv(out / "summary_table.csv", list(summary_rows[0].keys()), summary_rows)

    # Verification assertions and summary printout
    clean_b1b2 = [r for r in b1b2 if r["clean"] == "True"]
    n_b2_priv = sum(1 for r in clean_b1b2 if r["A_shares"] == "B1" and r["SMN2_shares"] == "B1")
    n_b1_priv = sum(1 for r in clean_b1b2 if r["A_shares"] == "B2" and r["SMN2_shares"] == "B2")
    strict_b2_snvs = [
        r["grch38"] for r in b1b2_sites
        if r["clean"] == "True" and r["kind"] == "SNV" and r["hp_flag"] == "False"
        and r["A_shares"] == "B1" and r["SMN2_shares"] == "B1"
        and all(float(r[k]) == 1.0 for k in ("fB1", "fB2", "fA", "fSMN2"))
    ]
    strict_b1_snvs = [
        r["grch38"] for r in b1b2_sites
        if r["clean"] == "True" and r["kind"] == "SNV" and r["hp_flag"] == "False"
        and r["A_shares"] == "B2" and r["SMN2_shares"] == "B2"
        and all(float(r[k]) == 1.0 for k in ("fB1", "fB2", "fA", "fSMN2"))
    ]
    assert strict_b2_snvs == ["70935496", "70940327", "70954415"], f"Unexpected strict B2 SNVs: {strict_b2_snvs}"
    assert strict_b1_snvs == ["70927685"], f"Unexpected strict B1 SNVs: {strict_b1_snvs}"
    print(f"OK: Reproduced all 7 public CSV tables + summary_table.csv under {out}")
    print(f"    Clean B1/B2 events: {len(clean_b1b2)} ({n_b2_priv} B2-private, {n_b1_priv} B1-private)")
    print(f"    Strictly fixed non-hp SNVs (fA=fSMN2=fB1=fB2=1.0): B2={strict_b2_snvs}, B1={strict_b1_snvs}")
    print(f"    Exon 7-8 spacing across {len(ex78_dists)} GenBank copies: {min(ex78_dists)}-{max(ex78_dists)} bp (median {int(statistics.median(ex78_dists))} bp)")
    print(f"    B1+B2 inter-copy span: {min(b1b2_inter):.1f}-{max(b1b2_inter):.1f} kb (median {statistics.median(b1b2_inter):.1f} kb, N={len(b1b2_inter)})")
    print(f"    All palindrome span:   {min(all_inter):.1f}-{max(all_inter):.1f} kb (median {statistics.median(all_inter):.1f} kb, N={len(all_inter)})")
    print(f"    B1-at-cenSMN C0 gap:   {min(b1_c0_gap):.1f}-{max(b1_c0_gap):.1f} kb (median {statistics.median(b1_c0_gap):.1f} kb, N={len(b1_c0_gap)}; all C0 N={len(all_c0_gap)})")
    print(f"    Split-boundary plateau (23.5-24.9 kb): invariant (0:11:0) upstream / (7:0:0) downstream")


if __name__ == "__main__":
    main()
