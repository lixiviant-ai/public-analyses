"""Render the Bottomly local-trend held-out replication figure from public results CSVs."""
from __future__ import annotations

import argparse
import csv
import shutil
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lixfig as lx

SOURCE = "Bottomly et al. (2011)  ·  SRA SRP004777 via ReCount  ·  CC BY"


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def render(results_dir: Path, preview_dir: Path | None, manifest_out: Path | None, strict_fonts: bool) -> None:
    exp4_path = results_dir / "exp4_method_replication.csv"
    lobo_path = results_dir / "bottomly_lobo_replication.csv"
    exp4_rows = {r["method_or_group"]: r for r in read_csv(exp4_path)}
    lobo_rows = read_csv(lobo_path)

    lx.use("plate", strict_fonts=strict_fonts)
    T = lx.T

    fig, (ax_l, ax_r) = lx.figure(
        headline="Extra DESeq2 local-trend calls replicate\nat roughly half the rate across batches.",
        deck="Bottomly et al. mouse striatum RNA-seq  ·  Same-sign replication at FDR < 0.10 in held-out batches",
        source=SOURCE,
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=(1.14, 1.0),
        gap=112,
    )

    panel_a_items = [
        ("Shared (parametric and local)", "Shared\n(param & local)", False),
        ("DESeq2 parametric (default)", "DESeq2\nparametric", False),
        ("Lixiviant Bulk (NB GLM)", "Lixiviant Bulk\n(NB GLM)", False),
        ("edgeR QL", "edgeR QL", False),
        ("Local-only extra", "Local-only\nextra", True),
        ("Lixiviant Bulk (exact 3v3)", "Exact 3v3 /\nDESeq2 useT", False),
    ]
    n_items = len(panel_a_items)
    y_pos = list(range(n_items - 1, -1, -1))
    vals = [float(exp4_rows[k]["ho_d2_fdr10_pct"]) for k, _, _ in panel_a_items]
    ns = [int(exp4_rows[k]["n_calls"]) for k, _, _ in panel_a_items]
    colors = [T.ink if emph else T.context for _, _, emph in panel_a_items]

    lx.axis(ax_l, grid="x", baseline=False, zero=False)
    ax_l.axvline(0, color=T.axis, linewidth=lx.px(2), zorder=1)
    ax_l.barh(y_pos[:5], vals[:5], height=0.56, color=colors[:5], zorder=3)
    ax_l.plot([0, 0], [y_pos[5] - 0.25, y_pos[5] + 0.25], color=T.muted, linewidth=lx.px(4), zorder=3)

    for idx, (y, val, n, (_, _, emph)) in enumerate(zip(y_pos, vals, ns, panel_a_items)):
        if idx < 5:
            lx.label(
                ax_l, val, y, f"{val:.1f}%  (n = {n:,})", dx=14,
                color=T.ink if emph else T.text,
                weight=500 if emph else 400,
                size=22,
            )
        else:
            lx.label(
                ax_l, 0, y, "0 calls  (min exact p = 0.10)", dx=16,
                color=T.muted, weight=400, size=22,
            )

    ax_l.set(
        xlim=(0, 124),
        ylim=(-0.6, n_items - 0.35),
        xticks=[0, 25, 50, 75, 100],
        xticklabels=["0", "25", "50", "75", "100%"],
        yticks=y_pos,
        yticklabels=[lbl for _, lbl, _ in panel_a_items],
        xlabel="Replicating in 14 held-out mice (%)",
    )
    ax_l.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_l.get_yticklabels()[4].set_color(T.ink)
    ax_l.get_yticklabels()[4].set_fontweight(500)
    ax_l.get_yticklabels()[5].set_color(T.muted)
    ax_l.set_title("Experiment 4 (3 vs. 3) in held-out Exp 6 & 7", pad=lx.px(28))

    lobo_map = {(r["fold"], r["set"]): r for r in lobo_rows}
    fold_order = [
        ("Exp4_3v3_Lior", f"Exp 4 (3v3)\n+{int(lobo_map[('Exp4_3v3_Lior', 'local_only_extra')]['n_calls'])} local-only"),
        ("Exp4_3v4_all", f"Exp 4 (full 3v4)\n+{int(lobo_map[('Exp4_3v4_all', 'local_only_extra')]['n_calls'])} local-only"),
        ("Exp7_3v4_all", f"Exp 7 (full 3v4)\n+{int(lobo_map[('Exp7_3v4_all', 'local_only_extra')]['n_calls'])} local-only"),
        ("Exp6_4v3_all", f"Exp 6 (full 4v3)\n+{int(lobo_map[('Exp6_4v3_all', 'local_only_extra')]['n_calls'])} local-only"),
    ]
    yb = list(range(len(fold_order) - 1, -1, -1))

    lx.axis(ax_r, grid="x", baseline=False, zero=False)

    for y, (fkey, _) in zip(yb, fold_order):
        r_sh = lobo_map[(fkey, "shared_param_local")]
        r_lo = lobo_map[(fkey, "local_only_extra")]
        v_sh = float(r_sh["pct_d2_fdr10"])
        v_lo = float(r_lo["pct_d2_fdr10"])

        ax_r.plot([v_lo, v_sh], [y, y], color=T.ink_dim, linewidth=lx.px(4), zorder=2)
        ax_r.scatter([v_sh], [y], s=lx.area(22), color=T.context, edgecolors=T.ground, linewidths=lx.px(3), zorder=4)
        ax_r.scatter([v_lo], [y], s=lx.area(26), color=T.ink, edgecolors=T.ground, linewidths=lx.px(3), zorder=5)

        lx.label(ax_r, v_lo, y, f"{v_lo:.1f}%", dx=-14, ha="right", color=T.ink, weight=500, size=22)
        lx.label(ax_r, v_sh, y, f"{v_sh:.1f}%", dx=16, ha="left", color=T.text, weight=400, size=22)

    handles = [
        Line2D([0], [0], marker="o", linestyle="", markersize=lx.px(16), markerfacecolor=T.ink, markeredgecolor=T.ground, markeredgewidth=lx.px(2)),
        Line2D([0], [0], marker="o", linestyle="", markersize=lx.px(14), markerfacecolor=T.context, markeredgecolor=T.ground, markeredgewidth=lx.px(2)),
    ]
    lx.legend(ax_r, handles, ["Local-only extra", "Shared (param & local)"], loc="upper left", bbox_to_anchor=(0.0, 1.03))

    ax_r.set(
        xlim=(-4, 102),
        ylim=(-0.6, len(fold_order) - 0.05),
        xticks=[0, 25, 50, 75, 100],
        xticklabels=["0", "25", "50", "75", "100%"],
        yticks=yb,
        yticklabels=[lbl for _, lbl in fold_order],
        xlabel="Replicating in the other two batches (%)",
    )
    ax_r.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_r.set_title("Leave-one-batch-out across all batches", pad=lx.px(28))

    alt = (
        "Two-panel horizontal comparison of cross-batch replication in Bottomly et al. mouse striatum RNA-seq. "
        "Left: among Experiment 4 (3 vs. 3) calls tested in 14 held-out mice from Experiments 6 and 7 at FDR < 0.10 with matching direction, "
        "75.4% of shared DESeq2 parametric-and-local calls (313 of 415), 74.7% of DESeq2 parametric calls (319 of 427), "
        "74.0% of Lixiviant Bulk NB GLM calls (310 of 419), and 70.5% of edgeR QL calls (332 of 471) replicate, "
        "compared with 41.5% of the 407 local-only extra calls (169 of 407); both exact 3-versus-3 randomization (minimum raw p = 0.10) and DESeq2 useT=TRUE make 0 calls. "
        "Right: leave-one-batch-out dumbbell plot across all four discovery folds shows local-only extra calls replicate at roughly half the shared rate in every batch: "
        "Experiment 4 3v3 (75.4% to 41.5%), Experiment 4 full 3v4 (71.7% to 45.4%), Experiment 7 full 3v4 (76.5% to 38.1%), and Experiment 6 full 4v3 (38.9% to 19.0%)."
    )
    caption = (
        "Cross-batch replication of DESeq2 local-trend calls in Bottomly et al. (2011; 21 mice across three sequencing experiments). "
        "Left: Experiment 4 (3 vs. 3 C57BL/6J vs. DBA/2J, 10,581 genes with row sum >= 10) evaluated in the 14 held-out mice from Experiments 6 and 7 (~experiment + strain, same direction, FDR < 0.10). "
        "The same gap holds under held-out edgeR QL (74.0% shared vs. 41.5% local-only) and a distribution-free 1,225-assignment within-batch permutation test (67.7% vs. 36.4% at BH < 0.10). "
        "Right: leave-one-batch-out replication across all three sequencing batches."
    )

    stem = HERE / "bottomly-local-trend-replication"
    out = lx.save(
        fig,
        stem,
        title="Extra DESeq2 local-trend calls replicate at roughly half the rate across batches.",
        alt=alt,
        caption=caption,
        inputs=[exp4_path, lobo_path],
    )
    json_manifest = stem.with_suffix(".json")
    if manifest_out is not None:
        manifest_out.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(json_manifest), str(manifest_out))
    elif json_manifest.exists():
        json_manifest.unlink()

    if preview_dir is not None:
        preview_dir.mkdir(parents=True, exist_ok=True)
        feed_png = lx.preview(out["png"])
        shutil.move(str(feed_png), str(preview_dir / feed_png.name))
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Render Bottomly local-trend replication figure.")
    parser.add_argument("--results", type=Path, default=HERE.parent / "results")
    parser.add_argument("--preview-dir", type=Path, default=None)
    parser.add_argument("--manifest-out", type=Path, default=None)
    parser.add_argument("--strict-fonts", action="store_true")
    args = parser.parse_args()
    render(args.results, args.preview_dir, args.manifest_out, args.strict_fonts)


if __name__ == "__main__":
    main()
