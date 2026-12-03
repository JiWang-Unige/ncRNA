#!/usr/bin/env python3
"""AUTH short paper, Fig. S8: SIRV endpoint-swap decoy control (E0.5, 15_layered_benchmark).
A  how a decoy is built (TSS of one SIRV isoform + intron chain of a second + TES of a third) and why marginal support
   (reads at the 5' end, at every junction, at the 3' end -- possibly from different molecules) does not test the linkage;
B  support profile among assessable items: 5' end, every junction, 3' end, and one read spanning TSS -> chain -> TES;
C  marginal read counts at the two ends (decoys are not weaker than true transcripts).
  figS8_sirv.py <sirv_items.tsv> <out prefix>   -> <prefix>.pdf, <prefix>.png
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                     # noqa: E402
import numpy as np                                  # noqa: E402
import pandas as pd                                 # noqa: E402
from matplotlib.patches import Rectangle            # noqa: E402

TRUTH, DECOY = "#2a78d6", "#eb6834"                 # reference categorical slots 1-2 (dataviz skill palette)
INK, INK2, GRID, READ = "#0b0b0b", "#52514e", "#e6e5e0", "#8a8984"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "axes.edgecolor": INK2, "axes.linewidth": 0.6,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "pdf.fonttype": 42})


def transcript(ax, exons, y, color, h=0.32, lw=1.0):
    ax.plot([exons[0][0], exons[-1][1]], [y, y], color=color, lw=lw, solid_capstyle="butt", zorder=1)
    for a, b in exons:
        ax.add_patch(Rectangle((a, y - h / 2), b - a, h, facecolor=color, edgecolor="none", zorder=2))


def panel_a(ax):
    t1 = [(4, 14), (30, 38), (60, 68), (84, 90)]
    t2 = [(10, 14), (30, 38), (46, 52), (60, 68), (84, 95)]
    t3 = [(10, 14), (30, 38), (60, 68), (84, 99)]
    dec = [(4, 14), (30, 38), (46, 52), (60, 68), (84, 99)]
    for i, (name, ex) in enumerate((("isoform 1", t1), ("isoform 2", t2), ("isoform 3", t3))):
        y = 6.2 - i * 0.75
        transcript(ax, ex, y, TRUTH)
        ax.text(-2, y, name, ha="right", va="center", fontsize=6.5, color=INK2)
    ax.text(-30, 7.05, "SIRV truth (one gene)", ha="left", va="center", fontsize=7, color=TRUTH, fontweight="bold")
    y = 3.45
    transcript(ax, dec, y, DECOY)
    ax.text(-2, y, "decoy", ha="right", va="center", fontsize=7, color=DECOY, fontweight="bold")
    for x, lab in ((4, "TSS of 1"), (49, "intron chain of 2"), (99, "TES of 3")):
        ax.text(x, y + 0.3, lab, ha="center", va="bottom", fontsize=6, color=INK2)
    # marginal evidence: reads from different molecules
    reads = [([(4, 14), (30, 36)], "5' end"), ([(33, 38), (46, 52), (60, 64)], "junctions"), ([(63, 68), (84, 99)], "3' end")]
    for i, (ex, lab) in enumerate(reads):
        yy = 2.3 - i * 0.55
        transcript(ax, ex, yy, READ, h=0.2, lw=0.8)
        ax.text(101, yy, f"{lab} ✓", ha="left", va="center", fontsize=6.5, color=INK)
    ax.text(-2, 1.75, "reads", ha="right", va="center", fontsize=7, color=INK2)
    ax.text(50, 0.35, "no single read: TSS → chain → TES  ✗", ha="center", va="center", fontsize=7, color=INK)
    ax.set_xlim(-30, 122)
    ax.set_ylim(0, 7.5)
    ax.axis("off")


def panel_b(ax, d):
    tr = d[(d["kind"] == "truth") & d["ass"]]
    dc = d[(d["kind"] == "decoy") & d["ass"]]
    crit = [("5' end", lambda x: x["n5"] >= 3), ("all\njunctions", lambda x: x["introns_supported"] == x["n_introns"]),
            ("3' end", lambda x: x["n3"] >= 3), ("one read\nend to end", lambda x: x["J"])]
    xs = np.arange(len(crit))
    w = 0.36
    for k, (df, col, lab) in enumerate(((tr, TRUTH, f"truth (n = {len(tr)})"), (dc, DECOY, f"decoy (n = {len(dc)})"))):
        v = [float(f(df).mean()) for _, f in crit]
        ax.bar(xs + (k - 0.5) * (w + 0.04), v, w, color=col, label=lab, zorder=2, linewidth=0)
        x, val = xs[-1] + (k - 0.5) * (w + 0.04), v[-1]                # value labels on the joint group only
        ax.text(x, val + 0.02, f"{val:.2f}", ha="center", va="bottom", fontsize=6, color=INK)
    ax.set_xticks(xs)
    ax.set_xticklabels([c for c, _ in crit], fontsize=6.3)
    ax.set_ylim(0, 1.16)
    ax.set_yticks([0, 0.5, 1.0])
    ax.set_ylabel("fraction of assessable items")
    ax.grid(axis="y", color=GRID, lw=0.6, zorder=0)
    ax.axvline(2.5, color=INK2, lw=0.5, ls=(0, (2, 2)))
    ax.text(1.0, 1.02, "marginal support (all 1.00)", ha="center", va="bottom", fontsize=6.3, color=INK2)
    ax.text(3.0, 1.09, "joint", ha="center", va="bottom", fontsize=6.3, color=INK2)
    ax.legend(frameon=False, fontsize=6.3, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.03), handlelength=1.0,
              columnspacing=1.0)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def panel_c(ax, d):
    tr = d[(d["kind"] == "truth") & d["ass"]]
    dc = d[(d["kind"] == "decoy") & d["ass"]]
    rng = np.random.default_rng(0)
    pos = {("n5", "truth"): 0.0, ("n5", "decoy"): 0.55, ("n3", "truth"): 1.5, ("n3", "decoy"): 2.05}
    for (col, kind), x in pos.items():
        df, c = (tr, TRUTH) if kind == "truth" else (dc, DECOY)
        v = np.log10(df[col].to_numpy())
        ax.scatter(x + rng.uniform(-0.17, 0.17, len(v)), v, s=3 if kind == "decoy" else 6, color=c,
                   alpha=0.25 if kind == "decoy" else 0.7, linewidths=0, zorder=2)
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        ax.plot([x - 0.22, x + 0.22], [med, med], color=INK, lw=1.2, zorder=3)
        ax.plot([x, x], [q1, q3], color=INK, lw=0.8, zorder=3)
        ax.text(x, np.max(v) + 0.12, f"{10 ** med:,.0f}", ha="center", va="bottom", fontsize=5.8, color=INK2)
    ax.set_xticks([0.275, 1.775])
    ax.set_xticklabels(["reads at 5' end\n(± 50 nt)", "reads at 3' end\n(± 50 nt)"], fontsize=6.3)
    ax.set_yticks([0, 1, 2, 3, 4])
    ax.set_yticklabels(["1", "10", "100", "1,000", "10,000"])
    ax.set_ylim(0, 4.6)
    ax.set_xlim(-0.45, 2.5)
    ax.set_ylabel("reads (log scale; median above)")
    ax.grid(axis="y", color=GRID, lw=0.6, zorder=0)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def main():
    d = pd.read_csv(sys.argv[1], sep="\t")
    out = sys.argv[2]
    fig = plt.figure(figsize=(7.2, 2.55))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.45, 1.0, 0.85], wspace=0.42, left=0.01, right=0.99, top=0.86, bottom=0.17)
    axes = [fig.add_subplot(gs[0, i]) for i in range(3)]
    panel_a(axes[0])
    panel_b(axes[1], d)
    panel_c(axes[2], d)
    for ax, lab in zip(axes, "ABC"):
        ax.text(0.0 if lab == "A" else -0.24, 1.08, lab, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom")
    fig.savefig(out + ".pdf")
    fig.savefig(out + ".png", dpi=300)


if __name__ == "__main__":
    main()
