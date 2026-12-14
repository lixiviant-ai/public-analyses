"""Render the SMN1/SMN2 carrier-aliasing and physical-scale barrier figure from public results CSVs."""
from __future__ import annotations

import argparse
import csv
import json
import shutil
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lixfig as lx

SOURCE = "Chin (2026) HPRC release-2 SMN atlas (438 haplotypes)  ·  Primary GenBank HPRC R2"


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def render(results_dir: Path, preview_dir: Path | None, manifest_out: Path | None, strict_fonts: bool) -> None:
    screen_rows = read_csv(results_dir / "carrier_screening_matrix.csv")
    scale_rows = read_csv(results_dir / "locus_scale_staircase.csv")

    afr_map = {r["rule_id"]: r for r in screen_rows if r["cohort"] == "AFR"}
    scale_map = {r["barrier_id"]: r for r in scale_rows}

    lx.use("plate", strict_fonts=strict_fonts)
    T = lx.T

    fig, (ax_l, ax_r) = lx.figure(
        headline="B1+B2 and exon-8 balance cut 2+0 aliasing—until\na 653 kb palindrome blocks 100 kb reads.",
        deck="HPRC release-2 SMN locus (438 haplotypes)  ·  AFR 1+1 aliasing vs. physical barriers",
        source=SOURCE,
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=(1.04, 1.08),
        gap=118,
    )

    # ------------------------------------------------------------------
    # Panel A (Left): AFR 1+1 non-carrier HWE false-positive rate across assay tiers
    # ------------------------------------------------------------------
    panel_a_items = [
        ("any_B",        "Any lineage B",     False, "16/28"),
        ("c3p80",        "c.*3+80T>G",        False, "11/28"),
        ("B_and_C0",     "Lineage B + C0",    False, "7/28"),
        ("B1_and_B2",    "Private B1 + B2",   True,  "0/28"),
        ("B1_B2_C0",     "B1 + B2 + C0",      False, "0/28"),
        ("B1_B2_ex8bal", "B1 + B2 + ex8 bal", True,  "0/28"),
    ]
    n_a = len(panel_a_items)
    y_a = list(range(n_a - 1, -1, -1))
    vals_a = [float(afr_map[k]["hwe_cond_fp_pct"]) for k, _, _, _ in panel_a_items]
    colors_a = [T.ink if emph else T.context for _, _, emph, _ in panel_a_items]

    lx.axis(ax_l, grid="x", baseline=False, zero=False)
    ax_l.axvline(0, color=T.axis, linewidth=lx.px(2), zorder=1)
    for y, val, col, (_, _, emph, note) in zip(y_a, vals_a, colors_a, panel_a_items):
        if val > 0.0:
            bar_w = max(val, 0.9)
            ax_l.barh([y], [bar_w], height=0.56, color=col, zorder=3)
            txt = f"{val:.1f}%  ({note})" if val >= 10 else f"{val:.2f}%  ({note})"
            lx.label(
                ax_l, bar_w, y, txt, dx=14,
                color=T.ink if emph else T.text,
                weight=500 if emph else 400,
                size=22,
            )
        else:
            ax_l.plot([0, 0], [y - 0.26, y + 0.26], color=T.ink, linewidth=lx.px(5), zorder=4)
            lx.label(
                ax_l, 0, y, f"0.00%  ({note})", dx=16,
                color=T.ink, weight=500, size=22,
            )

    ax_l.set(
        xlim=(0, 88),
        ylim=(-0.62, n_a - 0.35),
        xticks=[0, 20, 40, 60],
        xticklabels=["0", "20", "40", "60%"],
        yticks=y_a,
        yticklabels=[lbl for _, lbl, _, _ in panel_a_items],
        xlabel="AFR 1+1 HWE false-positive rate (obs / 28)",
    )
    ax_l.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    for i, (_, _, emph, _) in enumerate(panel_a_items):
        if emph:
            ax_l.get_yticklabels()[i].set_color(T.ink)
            ax_l.get_yticklabels()[i].set_fontweight(500)
    ax_l.set_title("AFR 1+1 non-carrier aliasing by assay tier", pad=lx.px(26))

    # ------------------------------------------------------------------
    # Panel B (Right): Log-scale physical barriers (kb) vs. read lengths
    # ------------------------------------------------------------------
    panel_b_items = [
        ("ex7_ex8_cis_phase",                 "Exon 7–8 phase",  False, "728 bp",     "right"),
        ("b1_b2_smn2_paralog_unique",         "B1 / B2 unique",  False, "5 kb",       "right"),
        ("a_smn2_paralog_unique",             "A / SMN2 unique", False, "15 kb",      "left"),
        ("cenSMN_B1_to_C0_NAIP",              "B1 ↔ C0 / NAIP",  False, "70.2 kb",    "left"),
        ("cenSMN_B1_to_telSMN_B2_palindrome", "B1 ↔ B2 arms",    True,  "594–694 kb", "left"),
    ]
    n_b = len(panel_b_items)
    y_b = list(range(n_b - 1, -1, -1))

    lx.axis(ax_r, grid="x", baseline=False, zero=False)
    ax_r.set_xscale("log")

    # Subtle read-length reference lines: 20 kb HiFi and 100 kb UL-ONT
    for x_ref, ref_lbl, ha_ref, dx_ref in [(20.0, "20 kb", "right", -8), (100.0, "100 kb", "left", 8)]:
        ax_r.axvline(x_ref, color=T.axis, linestyle="--", linewidth=lx.px(1.8), zorder=1)
        ax_r.annotate(
            ref_lbl,
            xy=(x_ref, n_b - 0.18),
            xytext=(dx_ref, 0),
            textcoords="offset points",
            ha=ha_ref,
            va="top",
            fontsize=lx.px(22),
            color=T.muted,
            fontweight=400,
        )

    for y, (bid, _, emph, span_txt, side) in zip(y_b, panel_b_items):
        row = scale_map[bid]
        lo = float(row["min_kb"])
        med = float(row["median_kb"])
        hi = float(row["max_kb"])
        col = T.ink if emph else T.context

        ax_r.plot([0.15, lo], [y, y], color=T.grid, linewidth=lx.px(2.5), zorder=2)
        halo = dict(facecolor=T.ground, edgecolor="none", pad=1.8)
        if hi / lo > 1.05:
            ax_r.plot([lo, hi], [y, y], color=col, linewidth=lx.px(11), solid_capstyle="round", zorder=3)
            ax_r.scatter([med], [y], s=lx.area(20), color=T.ground, edgecolors=T.ink, linewidths=lx.px(3), zorder=5)
            ax_r.annotate(
                f"{span_txt} (med {round(med)})",
                xy=(lo, y),
                xytext=(-16, 0),
                textcoords="offset points",
                ha="right", va="center",
                fontsize=lx.px(22),
                color=T.ink,
                fontweight=500,
                bbox=halo,
                zorder=6,
            )
        else:
            ax_r.scatter([med], [y], s=lx.area(22), color=col, edgecolors=T.ground, linewidths=lx.px(2.5), zorder=4)
            if side == "right":
                ax_r.annotate(
                    span_txt,
                    xy=(med, y),
                    xytext=(16, 0),
                    textcoords="offset points",
                    ha="left", va="center",
                    fontsize=lx.px(22),
                    color=T.text,
                    fontweight=400,
                    bbox=halo,
                    zorder=6,
                )
            else:
                ax_r.annotate(
                    span_txt,
                    xy=(med, y),
                    xytext=(-16, 0),
                    textcoords="offset points",
                    ha="right", va="center",
                    fontsize=lx.px(22),
                    color=T.text,
                    fontweight=400,
                    bbox=halo,
                    zorder=6,
                )

    ax_r.set(
        xlim=(0.15, 1800.0),
        ylim=(-0.62, n_b - 0.05),
        xticks=[0.15, 1.0, 10.0, 100.0, 1000.0],
        xticklabels=["150 bp", "1 kb", "10 kb", "100 kb", "1 Mb"],
        yticks=y_b,
        yticklabels=[lbl for _, lbl, _, _, _ in panel_b_items],
        xlabel="Minimum span to bridge or resolve (log scale)",
    )
    ax_r.minorticks_off()
    ax_r.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_r.get_yticklabels()[4].set_color(T.ink)
    ax_r.get_yticklabels()[4].set_fontweight(500)
    ax_r.set_title("Physical barriers across the SMN locus", pad=lx.px(26))

    alt = (
        "Two-panel comparison of SMN1/SMN2 silent-carrier marker aliasing and physical scale barriers across 438 HPRC release-2 haplotypes. "
        "Left: among African-ancestry 1+1 non-carriers under Hardy-Weinberg pairing (86 single-copy haplotypes, 28 observed diploid 1+1 individuals), "
        "typing any lineage-B marker flags 51.3% (16/28 observed), c.*3+80T>G flags 37.5% (11/28), lineage B plus C0 arm flags 21.8% (7/28), "
        "requiring private B1 plus B2 markers drops aliasing to 1.19% (0/28 observed; 0.38% with C0), and adding exon-8 dosage balance reaches 0.00% in AFR HPRC "
        "while leaving a pan-ethnic witness (HG00128 hap2 plus HG02809 pat). "
        "Right: log-scale plot of five physical barriers across the SMN locus from 150 bp to 1 Mb: "
        "exon 7 to exon 8 cis phase at 726 to 729 bp (median 728 bp), B1/B2/SMN2 unique paralog resolution at 5 kb, Lineage A/SMN2 unique paralog resolution at 15 kb HiFi, "
        "cenSMN B1 to C0/NAIP core boundary at 70.2 kb (0/42 at 20 kb HiFi, 42/42 at 100 kb ONT), "
        "and the cenSMN B1 to telSMN B2 mirrored palindrome at 594 to 694 kb (median 653 kb; 0/38 at 100 kb, requiring parental trio phasing or >700 kb spans)."
    )
    caption = (
        "Carrier-screening marker aliasing and physical scale barriers in the HPRC release-2 SMN atlas (438 resolved haplotypes; Chin, 2026) "
        "and primary GenBank HPRC R2 SMN copy sequences. Left: conditional Hardy-Weinberg false-positive rate among AFR 1+1 non-carriers "
        "with observed HPRC AFR 1+1 counts (n = 28) in parentheses; adding C0 leaves a single pan-ethnic witness (HG00128 hap2 + HG02809 pat) across all 438 haplotypes. "
        "Right: minimum physical span required to bridge or resolve five locus barriers against 20 kb PacBio HiFi and 100 kb ultra-long ONT read lengths."
    )

    stem = HERE / "smn-repeat-structure-identifiability"
    out = lx.save(
        fig,
        stem,
        title="B1+B2 and exon-8 balance cut 2+0 aliasing—until a 653 kb palindrome blocks 100 kb reads.",
        alt=alt,
        caption=caption,
        inputs=[
            results_dir / "carrier_screening_matrix.csv",
            results_dir / "locus_scale_staircase.csv",
            results_dir / "paralog_molecule_support.csv",
        ],
    )

    auto_manifest = stem.with_suffix(".json")
    audit = []
    if auto_manifest.exists():
        audit = json.loads(auto_manifest.read_text(encoding="utf-8")).get("audit", [])
    if manifest_out is not None and auto_manifest.exists():
        manifest_out.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(auto_manifest), str(manifest_out))
    elif auto_manifest.exists():
        auto_manifest.unlink()

    if preview_dir is not None:
        preview_dir.mkdir(parents=True, exist_ok=True)
        feed_png = lx.preview(out["png"])
        shutil.move(str(feed_png), str(preview_dir / feed_png.name))

    plt.close(fig)
    print(f"Rendered: {out['png']}")
    print(f"SVG:      {out['svg']}")
    print(f"Audit:    {audit}")
    if audit:
        raise SystemExit(f"Figure audit reported issues: {audit}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--results-dir", type=Path, default=HERE.parent / "results")
    ap.add_argument("--preview-dir", type=Path, default=None)
    ap.add_argument("--manifest-out", type=Path, default=None)
    ap.add_argument("--strict-fonts", action="store_true")
    args = ap.parse_args()
    render(args.results_dir, args.preview_dir, args.manifest_out, args.strict_fonts)


if __name__ == "__main__":
    main()
