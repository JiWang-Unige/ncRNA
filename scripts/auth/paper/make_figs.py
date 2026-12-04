#!/usr/bin/env python3
"""AUTH manuscript figures from the frozen result files (no analysis is redone).
  make_figs.py <data dir> <out dir>
Main: Fig1 locus-level discrimination (WTC11); Fig2 molecule-level pairing in WTC11 and the locus/molecule discordance;
Fig3 pairing effects in WTC11, H1 and K562; Fig4 training objective x model form x model family (post hoc analysis B,
docs/auth/b/); Fig5 marginal support versus joint molecular structure (SIRV decoys, two loci).
Supplementary: FigS1 H1 locus-level transfer; FigS2 pairing robustness; FigS3 linked-molecule strata; FigS4 LRGASP audit;
FigS5 depth sensitivity of the molecule labels (post hoc analyses A + C + D, docs/auth/acd/).
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                       # noqa: E402
import numpy as np                                    # noqa: E402
from matplotlib.patches import Rectangle              # noqa: E402

BLUE, ORANGE, AQUA, VIOLET, MAGENTA, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#6250d6", "#e87ba4", "#eda100"
GRAY, LGRAY, INK, INK2, GRID = "#8a8984", "#c9c8c2", "#0b0b0b", "#52514e", "#e6e5e0"
SUP, OBS, NOV = BLUE, "#b9cfe9", ORANGE
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "axes.edgecolor": INK2, "axes.linewidth": 0.6,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "pdf.fonttype": 42, "legend.frameon": False,
                     "axes.titlesize": 7})
D = OUT = None


def J(f):
    return json.load(open(os.path.join(D, f)))


def clean(ax, grid="y"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    if grid:
        ax.grid(axis=grid, color=GRID, lw=0.6, zorder=0)


def letter(ax, s, x=-0.16, y=1.04):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="left")


def tx(ax, ex, y, color, h=0.26, lw=0.9, z=2):
    ax.plot([ex[0][0], ex[-1][1]], [y, y], color=color, lw=lw, zorder=z, solid_capstyle="butt")
    for a, b in ex:
        ax.add_patch(Rectangle((a, y - h / 2), b - a, h, color=color, lw=0, zorder=z + 1))


def save(fig, name):
    fig.savefig(f"{OUT}/{name}.pdf")
    fig.savefig(f"{OUT}/{name}.png", dpi=300)
    plt.close(fig)


def pr_panel(ax, ev, meths, title, legend=True, labels=None):
    for m, lab, col in meths:
        p, ci = ev["pooled"][m], ev["ci95"][m]
        ax.errorbar(p["recall"], p["prec_known"], xerr=[[p["recall"] - ci["recall"][0]], [ci["recall"][1] - p["recall"]]],
                    yerr=[[p["prec_known"] - ci["prec_known"][0]], [ci["prec_known"][1] - p["prec_known"]]],
                    fmt="o", ms=5, color=col, ecolor=col, elinewidth=0.8, capsize=0, zorder=3, label=lab,
                    mec="white" if col != LGRAY else INK2, mew=0.6)
    ax.set_xlim(0.15, 0.5)
    ax.set_ylim(0, 0.85)
    ax.set_xlabel("recall (truth lncRNA loci recovered)")
    ax.set_ylabel("precision (supported / decided units)")
    ax.set_title(title, loc="left")
    clean(ax, "both")
    if legend:
        ax.legend(fontsize=5.8, loc="upper left", handletextpad=0.2, borderaxespad=0.2, labelspacing=0.3)


def composition(ax, rows, title):
    for i, (lab, r) in enumerate(rows):
        b = 0
        for key, col in (("true", SUP), ("uncertain", OBS), ("wrong", NOV)):
            ax.bar(i, r[key], 0.62, bottom=b, color=col, lw=0, zorder=2)
            b += r[key]
        ax.text(i, b + 0.02 * b + 10, f"{r['wrong']}", ha="center", fontsize=6, color=ORANGE)
    ax.set_xticks(range(len(rows)))
    ax.set_xticklabels([r[0] for r in rows], fontsize=6.2)
    ax.set_ylabel("predicted units")
    ax.set_title(title, loc="left")
    clean(ax)


# ------------------------------------------------------------------ Fig. 1
def fig1():
    A, G1 = J("AUTH_RESULT.json")["main"], J("G1_REGION.json")
    fig = plt.figure(figsize=(7.2, 4.3))
    gs = fig.add_gridspec(2, 3, height_ratios=[0.62, 1.15], hspace=0.5, wspace=0.45, left=0.07, right=0.985, top=0.96, bottom=0.11)
    ax = fig.add_subplot(gs[0, :])
    ax.set_xlim(0, 100)
    ax.set_ylim(-0.6, 5.3)
    ax.axis("off")
    ax.plot([2, 98], [3.9, 3.9], color=LGRAY, lw=1.2)
    ax.text(2, 4.02, "genome\n(one strand)", fontsize=6.0, color=INK2, va="bottom")
    for x, h in ((12, 1.0), (54, 0.6)):
        ax.add_patch(Rectangle((x - 0.6, 3.95), 1.2, h, color=BLUE, lw=0))
    for x, h in ((26, 0.35), (40, 0.9), (48, 0.25), (72, 0.75), (85, 0.4)):
        ax.add_patch(Rectangle((x - 0.6, 3.95), 1.2, h, color=ORANGE, lw=0))
    ax.text(12, 5.05, "CAGE start", color=BLUE, fontsize=6.3, ha="center")
    ax.text(40, 5.05, "3′-end site", color=ORANGE, fontsize=6.3, ha="center")
    for (s, e), y, col in (((12, 26), 3.1, OBS), ((12, 40), 2.65, SUP), ((12, 48), 2.2, OBS), ((54, 72), 3.1, SUP), ((54, 85), 2.65, NOV)):
        ax.add_patch(Rectangle((s, y - 0.16), e - s, 0.32, color=col, lw=0))
    ax.text(99, 1.1, "candidate units: each start\n× its 20 nearest downstream\nends; best unit per start,\nthen the top fraction q", fontsize=5.8, color=INK2, ha="right", va="center")
    tx(ax, [(12, 17), (33, 40)], 1.15, GRAY, h=0.2)
    tx(ax, [(54, 60), (66, 72)], 1.15, GRAY, h=0.2)
    ax.text(2, 1.15, "held-out long reads\n(labels only)", fontsize=6, color=INK2, va="center")
    for i, (lab, col) in enumerate((("supported: matches a long-read lncRNA locus", SUP), ("overlaps an observed transcript only", OBS),
                                    ("unsupported: no long-read overlap", NOV))):
        ax.add_patch(Rectangle((2 + i * 33, -0.45), 1.6, 0.32, color=col, lw=0))
        ax.text(4.2 + i * 33, -0.29, lab, fontsize=6, va="center")
    letter(ax, "a", x=-0.03, y=0.95)
    ax = fig.add_subplot(gs[1, 0])
    pr_panel(ax, A, [("R0", "evidence rule", GRAY), ("R2", "best simple rule", LGRAY), ("isoquant", "IsoQuant (long reads)", VIOLET),
                     ("stringtie", "StringTie2 (long reads)", MAGENTA), ("model", "learned locus-level model", AQUA)],
             "WTC11, held-out chromosomes")
    letter(ax, "b")
    ax = fig.add_subplot(gs[1, 1])
    composition(ax, [("evidence\nrule", A["labels"]["final_R0"]), ("best\nrule", A["labels"]["final_R2"]),
                     ("learned\nmodel", A["labels"]["final_model"])], "predicted units")
    letter(ax, "c")
    ax = fig.add_subplot(gs[1, 2])
    v = G1["variants"]
    rows = [("evidence rule", G1["R0_test"]["prec_known"], GRAY), ("CAGE tags only", v["cage_only_all"]["test"]["prec_known"], LGRAY),
            ("3′ signal only", v["quant_only_all"]["test"]["prec_known"], LGRAY), ("length + rank", v["geometry_all"]["test"]["prec_known"], LGRAY),
            ("signal and density\n(5 features)", v["signal_density_all"]["test"]["prec_known"], BLUE), ("all 18 features", v["full_all"]["test"]["prec_known"], AQUA)]
    ys = np.arange(len(rows))[::-1]
    for y, (lab, val, col) in zip(ys, rows):
        ax.barh(y, val, 0.62, color=col, lw=0, zorder=2)
        ax.text(val + 0.01, y, f"{val:.2f}", va="center", fontsize=6)
    ax.set_yticks(ys)
    ax.set_yticklabels([r[0] for r in rows], fontsize=6.2)
    ax.set_xlim(0, 0.62)
    ax.set_xlabel("precision (held-out)")
    ax.set_title("feature-set controls", loc="left")
    clean(ax, "x")
    letter(ax, "d", x=-0.66)
    save(fig, "Fig1")


# ------------------------------------------------------------------ Fig. 2
def pairing_schematic(ax):
    ax.set_xlim(0, 100)
    ax.set_ylim(0.2, 4.7)
    ax.axis("off")
    ax.plot([3, 97], [3.6, 3.6], color=LGRAY, lw=1.2)
    ax.add_patch(Rectangle((7.4, 3.65), 1.2, 0.9, color=BLUE, lw=0))
    ax.text(8, 4.62, "one start", color=BLUE, fontsize=6.3, ha="center")
    for x, h, n in ((22, 0.2, 0), (35, 0.85, 6), (50, 0.35, 0), (64, 0.55, 2), (80, 0.3, 0)):
        ax.add_patch(Rectangle((x - 0.6, 3.65), 1.2, h, color=ORANGE, lw=0))
        ax.text(x, 3.22, f"{n}", fontsize=6, ha="center", color=INK2)
    ax.text(50, 4.62, "candidate ends (bar height = 3′-end signal)", color=ORANGE, fontsize=6.3, ha="center")
    ax.text(97, 2.2, "numbers under the ends: molecules\nthat link this start to the end", fontsize=6, ha="right", va="center", color=INK2)
    for e, y in ((35, 2.55), (35, 2.15), (64, 1.75)):
        ax.plot([8, e], [y, y], color=GRAY, lw=1.0)
        ax.plot([8, 8], [y - 0.12, y + 0.12], color=GRAY, lw=1.0)
        ax.plot([e, e], [y - 0.12, y + 0.12], color=GRAY, lw=1.0)
    ax.text(3, 0.75, "Top-1: the end ranked first by a method is supported by ≥ 2 linking molecules.   "
                     "Strongest end: the end with the most 3′-end reads (no training).", fontsize=6.0, va="center")


def fig2():
    W, P, X = J("E1_G8CI.json"), J("POSTHOC.json"), J("PAPER_EXTRA.json")
    fig = plt.figure(figsize=(7.2, 4.1))
    gs = fig.add_gridspec(2, 3, height_ratios=[0.48, 1.2], hspace=0.42, wspace=0.6, left=0.115, right=0.985, top=0.97, bottom=0.1)
    ax = fig.add_subplot(gs[0, :])
    pairing_schematic(ax)
    letter(ax, "a", x=-0.11, y=0.9)
    ax = fig.add_subplot(gs[1, 0])
    rows = [("random", W["top1"]["random"], W["ci95"]["random"], LGRAY), ("distance rule", W["top1"]["E0"], W["ci95"]["E0"], GRAY),
            ("strongest end", W["top1"]["G8"], W["ci95"]["G8"], BLUE), ("5 features", W["top1"]["E2"], W["ci95"]["E2"], BLUE),
            ("18 features", W["top1"]["E4"], W["ci95"]["E4"], AQUA), ("locus model", W["top1"]["E3"], W["ci95"]["E3"], ORANGE)]
    ys = np.arange(len(rows))[::-1]
    for y, (lab, v, ci, col) in zip(ys, rows):
        ax.barh(y, v, 0.66, color=col, lw=0, zorder=2)
        ax.plot(ci, [y, y], color=INK, lw=0.7, zorder=3)
        ax.text(min(ci[1] + 0.02, 0.93), y, f"{v:.2f}", va="center", fontsize=5.8)
    ax.set_yticks(ys)
    ax.set_yticklabels([r[0] for r in rows], fontsize=6.2)
    ax.set_xlim(0, 1)
    ax.set_xlabel("Top-1 (261 WTC11 start groups)")
    ax.set_title("molecule-level pairing", loc="left")
    clean(ax, "x")
    letter(ax, "b", x=-0.55)
    Dd = J("ACD_RESULT.json")["D"]["WTC11"]
    sub = gs[1, 1].subgridspec(2, 1, hspace=0.75)
    t = P["test"]["G11_candidates"]
    tt = Dd["tx100"]["candidates"]
    for r, (cells, rowlab) in enumerate((((t["s50_and_supported"], t["s50_not_supported"], t["supported_not_s50"], t["neither"]), "truth locus"),
                                         ((tt["match_and_supported"], tt["match_not_supported"], tt["supported_not_match"], tt["neither"]), "truth transcript"))):
        ax = fig.add_subplot(sub[r, 0])
        a, b, c, d = cells
        M = np.array([[a, b], [c, d]], float)
        ax.imshow(M / M.sum(), cmap="Blues", vmin=0, vmax=0.6, aspect="auto")
        for (i, j), val in np.ndenumerate(M):
            ax.text(j, i, f"{int(val):,}", ha="center", va="center", fontsize=6.2, color=INK if M[i, j] / M.sum() < 0.35 else "white")
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["≥ 2 linking\nmolecules", "< 2"] if r == 1 else ["", ""], fontsize=6.0)
        ax.set_yticks([0, 1])
        ax.set_yticklabels([f"matches a\n{rowlab}", "does not"], fontsize=5.8)
        ax.tick_params(length=0)
        if r == 0:
            ax.set_title(f"same {int(M.sum()):,} candidate ends", loc="left")
            letter(ax, "c", x=-0.75, y=1.12)
        else:
            ax.set_title("both ends within 100 nt", loc="left", fontsize=6.0, color=INK2)
    ax = fig.add_subplot(gs[1, 2])
    g = X["G11_paired"]
    tr = Dd["tx100"]
    cats = [g["s50_rate"],
            {"E2": tr["match_rate"]["E2"], "E3": tr["match_rate"]["E3"], "diff": tr["paired_match"]["E3-E2"]["diff"],
             "ci95": tr["paired_match"]["E3-E2"]["ci95"]},
            g["supported_rate"]]
    for i, r in enumerate(cats):
        ax.plot([i - 0.13, i + 0.13], [r["E2"], r["E3"]], color=LGRAY, lw=1, zorder=1)
        ax.plot(i - 0.13, r["E2"], "o", color=BLUE, ms=5, mec="white", mew=0.5, zorder=3, label="5-feature model" if i == 0 else None)
        ax.plot(i + 0.13, r["E3"], "o", color=ORANGE, ms=5, mec="white", mew=0.5, zorder=3, label="locus-level model" if i == 0 else None)
        ax.text(i, 1.0, f"{r['diff']:+.3f}\n[{r['ci95'][0]:+.3f},\n{r['ci95'][1]:+.3f}]", ha="center", va="bottom", fontsize=5.2, color=INK2)
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["top end:\nlocus\nmatch", "transcript\nmatch", "molecule-\nsupported"], fontsize=5.8)
    ax.set_xlim(-0.5, 2.5)
    lo = min(min(r["E2"], r["E3"]) for r in cats)
    ax.set_ylim(max(0.0, lo - 0.12), 1.0)
    ax.set_ylabel("fraction of start groups")
    ax.set_title("same 261 groups", loc="left", y=1.13)
    ax.legend(fontsize=5.4, loc="upper left", handletextpad=0.2)
    clean(ax)
    letter(ax, "d", x=-0.35)
    save(fig, "Fig2")


# ------------------------------------------------------------------ Fig. 3
def fig3():
    W, H, K, P2 = J("E1_G8CI.json"), J("H1_RESULT.json"), J("K562_RESULT.json"), J("POSTHOC2.json")
    AK = J("ACD_RESULT.json")["A"]["main"]
    fig = plt.figure(figsize=(7.2, 3.5))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 0.72], wspace=1.05, left=0.07, right=0.985, top=0.83, bottom=0.14)
    ax = fig.add_subplot(gs[0, 0])
    cells = [("WTC11 · PacBio\n261 groups", W["top1"], W["ci95"], "E4", "E3"),
             ("H1 · PacBio\n153 groups", {**H["main"]["top1"], "random": H["main"]["random"]}, {**H["main"]["ci95"], "random": J("H1_G8_RANDOM.json")["ci95_random"]}, "E4", "E3"),
             ("K562 · TIF-Seq2\n260 groups", {**K["main"]["top1"], "random": K["main"]["random"], "V1": AK["top1"]["V1"]},
              {**K["main"]["ci95"], "V1": AK["ci95"]["V1"]}, "E2t", "V1")]
    meths = [("random", "random", LGRAY), ("G8", "strongest end", BLUE), ("learn", "learned within start", AQUA), ("region", "locus-level model", ORANGE)]
    for k, (lab, top, ci, ml, mr) in enumerate(cells):
        for j, (key, mlab, col) in enumerate(meths):
            m = {"random": "random", "G8": "G8", "learn": ml, "region": mr}[key]
            x = k * 5 + j
            if m is None:
                ax.text(x, 0.03, "n/a", ha="center", fontsize=5.6, color=INK2)
                continue
            v = top[m]
            ax.bar(x, v, 0.8, color=col, lw=0, zorder=2, label=mlab if k == 0 else None)
            if m in ci:
                ax.plot([x, x], ci[m], color=INK, lw=0.7, zorder=3)
            ax.text(x, (ci[m][1] if m in ci else v) + 0.02 + (0.04 if j == 2 else 0), f"{v:.2f}", ha="center", fontsize=5.5, color=INK2)
        ax.text(k * 5 + 1.5, -0.06, lab, ha="center", va="top", fontsize=6.3)
    ax.set_xticks([])
    ax.set_ylim(0, 1.0)
    ax.set_ylabel("Top-1 (supported end ranked first)")
    ax.legend(fontsize=6, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.0), handlelength=1.0, columnspacing=1.0, frameon=False)
    clean(ax)
    letter(ax, "a", x=-0.1, y=1.14)
    ax = fig.add_subplot(gs[0, 1])
    Kc = P2["k562"]["with_coding"]["paired"]["E2t-G8"]
    rows = [("strongest end − random", None, BLUE),
            ("WTC11", W["paired"]["G8-random"], BLUE), ("H1", None, BLUE), ("K562", K["main"]["paired"]["G8-random"], BLUE),
            ("learned within start − strongest end", None, AQUA),
            ("WTC11", W["paired"]["E4-G8"], AQUA), ("H1", H["main"]["paired"]["E4-G8"], AQUA), ("K562", K["main"]["paired"]["E2t-G8"], AQUA),
            ("K562, coding loci included", Kc, AQUA),
            ("locus-level model − strongest end", None, ORANGE),
            ("WTC11", W["paired"]["E3-G8"], ORANGE), ("H1", H["main"]["paired"]["E3-G8"], ORANGE), ("K562", AK["paired"]["V1-G8"], ORANGE)]
    h1_gr = {k: J("H1_G8_RANDOM.json")[k] for k in ("diff", "ci95")}
    ys = np.arange(len(rows))[::-1]
    ax.axvspan(-0.05, 0.05, color=GRID, zorder=0)
    ax.axvline(0, color=INK2, lw=0.6)
    labels = []
    for y, (lab, r, col) in zip(ys, rows):
        if r is None and lab != "H1":
            labels.append(lab)
            continue
        if lab == "H1" and r is None:
            r = h1_gr
        labels.append("    " + lab)
        if r["ci95"]:
            ax.plot(r["ci95"], [y, y], color=col, lw=1.3, zorder=2)
        ax.plot(r["diff"], y, "o", color=col, ms=4.5, mec="white", mew=0.5, zorder=3)
    ax.set_yticks(ys)
    ax.set_yticklabels(labels, fontsize=6)
    for t, (lab, r, col) in zip(ax.get_yticklabels(), rows):
        if r is None and lab != "H1":
            t.set_fontweight("bold")
            t.set_color(col)
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(-0.33, 0.65)
    ax.set_xticks([-0.2, 0, 0.2, 0.4])
    ax.set_xlabel("Top-1 difference (95% CI)")
    clean(ax, "x")
    letter(ax, "b", x=-1.0, y=1.14)
    save(fig, "Fig3")


# ------------------------------------------------------------------ Fig. 4 (post hoc B)
OBJ_STYLE = (("MOL", "molecule labels", AQUA), ("END", "both ends match a transcript", VIOLET),
             ("LOCtw", "locus labels, published model", ORANGE), ("LOC", "locus labels, supported vs rest", MAGENTA))
FORM_LAB = {"G": "global", "W": "within start"}


def fig4():
    """Training objective x model form x model family on the same candidates and features (post hoc analysis B)."""
    B = J("B_RESULT.json")
    fig = plt.figure(figsize=(7.2, 3.9))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.25, 0.8], height_ratios=[1, 1], wspace=0.42, hspace=0.62,
                          left=0.235, right=0.985, top=0.87, bottom=0.11)
    ax = fig.add_subplot(gs[:, 0])
    rows = []
    for o, lab, col in OBJ_STYLE:
        forms = ("G",) if o == "LOCtw" else ("G", "W")
        rows.append((None, lab, col))
        for f in forms:
            for fa in ("lin", "gbm"):
                rows.append((f"{o}-{f}-{fa}", f"{FORM_LAB[f]}, {'linear' if fa == 'lin' else 'boosted trees'}", col))
    ys = np.arange(len(rows))[::-1]
    ax.axvspan(-0.05, 0.05, color=GRID, zorder=0)
    ax.axvline(0, color=INK2, lw=0.6)
    labels = []
    for y, (m, lab, col) in zip(ys, rows):
        if m is None:
            labels.append(lab)
            continue
        labels.append("    " + lab)
        for k, (ds, mk, off) in enumerate((("wtc11", "o", 0.17), ("h1", "s", -0.17))):
            d = B[ds]["pairing"]["paired"][f"{m}-G8"]
            ax.plot(d["ci95"], [y + off, y + off], color=col, lw=1.1, zorder=2, alpha=1.0 if ds == "wtc11" else 0.65)
            ax.plot(d["diff"], y + off, mk, color=col if ds == "wtc11" else "white", mec=col, mew=0.9, ms=3.8, zorder=3)
    ax.set_yticks(ys)
    ax.set_yticklabels(labels, fontsize=6)
    ax.set_ylim(-0.7, len(rows) - 0.4)
    for t, (m, lab, col) in zip(ax.get_yticklabels(), rows):
        if m is None:
            t.set_fontweight("bold")
            t.set_color(col)
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(-0.62, 0.34)
    ax.set_xticks([-0.6, -0.4, -0.2, 0, 0.2])
    ax.set_xlabel("Top-1 difference from the strongest end (95% CI)")
    ax.plot([], [], "o", color=INK2, ms=3.8, label="WTC11 (261 groups)")
    ax.plot([], [], "s", color="white", mec=INK2, mew=0.9, ms=3.8, label="H1 (153 groups)")
    ax.legend(fontsize=6, loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=2, handlelength=1.0, frameon=False)
    clean(ax, "x")
    letter(ax, "a", x=-0.51, y=1.03)
    for k, (ds, title) in enumerate((("wtc11", "WTC11"), ("h1", "H1"))):
        ax = fig.add_subplot(gs[k, 1])
        lo, pr = B[ds]["locus"], B[ds]["pairing"]["paired"]
        ax.axhspan(-0.05, 0.05, color=GRID, zorder=0)
        ax.axhline(0, color=INK2, lw=0.6)
        for o, lab, col in OBJ_STYLE:
            for f in (("G",) if o == "LOCtw" else ("G", "W")):
                for fa in ("lin", "gbm"):
                    m = f"{o}-{f}-{fa}"
                    x, y = lo["pooled"][m]["prec_known"], pr[f"{m}-G8"]["diff"]
                    ax.plot(x, y, "o" if f == "G" else "^", color=col if fa == "lin" else "white", mec=col, mew=0.9,
                            ms=4.2, zorder=3)
        x0 = lo["R0"]["prec_known"]
        ax.axvline(x0, color=LGRAY, lw=0.7, ls=(0, (2, 2)), zorder=1)
        ax.text(x0 + 0.01, -0.48, "evidence rule", fontsize=5.2, color=INK2, va="bottom")
        ax.set_xlim(0.1, 0.8)
        ax.set_ylim(-0.5, 0.17)
        ax.set_ylabel("Top-1 − strongest end", fontsize=6.2)
        ax.set_title(f"{title}: locus precision vs end choice", loc="left", fontsize=6.4)
        clean(ax)
        if k == 1:
            ax.set_xlabel("Locus-level precision")
        letter(ax, "b" if k == 0 else "c", x=-0.3, y=1.06)
    hs = [plt.Line2D([], [], ls="", marker="o", color=INK2, ms=4), plt.Line2D([], [], ls="", marker="^", color=INK2, ms=4),
          plt.Line2D([], [], ls="", marker="o", color="white", mec=INK2, mew=0.9, ms=4)]
    fig.legend(hs, ["global", "within start", "boosted trees (open)"], fontsize=6, loc="upper right",
               bbox_to_anchor=(0.995, 1.0), ncol=3, handlelength=0.8, columnspacing=0.9, frameon=False)
    save(fig, "Fig4")


# ------------------------------------------------------------------ Fig. 5
def case_panel(ax, case, title):
    ends, t = case["ends"], case["tss"]
    xs = np.array([abs(e["end"] - t) / 1000 for e in ends])
    sig = np.array([e["quant_signal"] for e in ends])
    reads = np.array([e["reads"] for e in ends])
    s50 = np.array([e["s50"] for e in ends])
    top_s = min(range(len(ends)), key=lambda i: ends[i]["rank_E2"])
    top_l = min(range(len(ends)), key=lambda i: ends[i]["rank_E3"])
    for x_, sg, s5 in zip(xs, sig, s50):
        ax.plot([x_, x_], [0, np.log1p(sg)], color=YELLOW if s5 else LGRAY, lw=2, zorder=2, solid_capstyle="butt")
    ax.set_ylabel("3′-end signal, log(1 + x)")
    ymax = np.log1p(sig.max()) * 1.45
    ax.set_ylim(0, ymax)
    ax2 = ax.twinx()
    ax2.scatter(xs, reads, s=12, color=INK, zorder=4, lw=0)
    ax2.set_ylabel("linking molecules")
    ax2.set_ylim(0, max(reads.max() * 1.45, 5))
    ax2.spines["top"].set_visible(False)
    span = xs.max() - min(xs.min(), 0)
    ax.set_xlim(min(xs.min(), 0) - 0.03 * span, xs.max() + 0.05 * span)
    for i, lab, col, f in ((top_s, "strongest end\n(5-feature model)", BLUE, 0.97), (top_l, "locus-level\nmodel", ORANGE, 0.74)):
        lo, hi = ax.get_xlim()
        pos = (xs[i] - lo) / (hi - lo)
        ha = "left" if pos < 0.2 else "right" if pos > 0.8 else "center"
        ax.annotate(lab, (xs[i], np.log1p(sig[i])), (xs[i], ymax * f), fontsize=5.6, ha=ha, va="top", color=col,
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.6))
    ax.set_xlabel("distance from the start (kb)")
    ax.set_title(title, loc="left")
    for s in ("top",):
        ax.spines[s].set_visible(False)


def fig5():
    X = J("PAPER_EXTRA.json")
    import csv
    items = list(csv.DictReader(open(os.path.join(D, "sirv_items.tsv")), delimiter="\t"))
    for r in items:
        for k in ("n5", "n3", "n_introns", "introns_supported"):
            r[k] = int(r[k])
        for k in ("ass", "M", "J"):
            r[k] = r[k] == "True"
    fig = plt.figure(figsize=(7.2, 4.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.25, 1], hspace=0.55, wspace=0.42, left=0.06, right=0.94, top=0.9, bottom=0.1)
    ax = fig.add_subplot(gs[0, 0])
    t1, t2, t3 = [(4, 14), (30, 38), (60, 68), (84, 90)], [(10, 14), (30, 38), (46, 52), (60, 68), (84, 95)], [(10, 14), (30, 38), (60, 68), (84, 99)]
    dec = [(4, 14), (30, 38), (46, 52), (60, 68), (84, 99)]
    for i, (name, ex) in enumerate((("isoform 1", t1), ("isoform 2", t2), ("isoform 3", t3))):
        yv = 6.2 - i * 0.75
        tx(ax, ex, yv, BLUE)
        ax.text(-2, yv, name, ha="right", va="center", fontsize=6.3, color=INK2)
    ax.text(-30, 7.05, "SIRV spike-in (one gene)", ha="left", va="center", fontsize=6.6, color=BLUE, fontweight="bold")
    tx(ax, dec, 3.45, ORANGE)
    ax.text(-2, 3.45, "decoy", ha="right", va="center", fontsize=6.6, color=ORANGE, fontweight="bold")
    for xx, lab in ((4, "start of 1"), (49, "intron chain of 2"), (99, "end of 3")):
        ax.text(xx, 3.75, lab, ha="center", va="bottom", fontsize=5.8, color=INK2)
    for i, (ex, lab) in enumerate((([(4, 14), (30, 36)], "5′ end ✓"), ([(33, 38), (46, 52), (60, 64)], "junctions ✓"), ([(63, 68), (84, 99)], "3′ end ✓"))):
        yv = 2.3 - i * 0.55
        tx(ax, ex, yv, GRAY, h=0.18, lw=0.8)
        ax.text(101, yv, lab, ha="left", va="center", fontsize=6.2)
    ax.text(-2, 1.75, "reads", ha="right", va="center", fontsize=6.4, color=INK2)
    ax.text(50, 0.35, "no single read: start → chain → end  ✗", ha="center", va="center", fontsize=6.6)
    ax.set_xlim(-30, 122)
    ax.set_ylim(0, 7.5)
    ax.axis("off")
    letter(ax, "a", x=0.0, y=0.98)
    ax = fig.add_subplot(gs[0, 1])
    tr = [r for r in items if r["kind"] == "truth" and r["ass"]]
    dc = [r for r in items if r["kind"] == "decoy" and r["ass"]]
    crit = [("5′ end", lambda r: r["n5"] >= 3), ("all\njunctions", lambda r: r["introns_supported"] == r["n_introns"]),
            ("3′ end", lambda r: r["n3"] >= 3), ("one read,\nend to end", lambda r: r["J"])]
    xs = np.arange(len(crit))
    for k, (rows, col, lab) in enumerate(((tr, BLUE, f"SIRV isoforms (n = {len(tr)})"), (dc, ORANGE, f"decoys (n = {len(dc):,})"))):
        v = [float(np.mean([f(r) for r in rows])) for _, f in crit]
        ax.bar(xs + (k - 0.5) * 0.4, v, 0.36, color=col, label=lab, zorder=2, lw=0)
        ax.text(xs[-1] + (k - 0.5) * 0.4, v[-1] + 0.02, f"{v[-1]:.2f}", ha="center", fontsize=5.8)
    ax.set_xticks(xs)
    ax.set_xticklabels([c for c, _ in crit], fontsize=6)
    ax.set_ylim(0, 1.18)
    ax.set_yticks([0, 0.5, 1])
    ax.set_ylabel("fraction of assessable items")
    ax.axvline(2.5, color=INK2, lw=0.5, ls=(0, (2, 2)))
    ax.text(1.0, 1.02, "each part supported (all 1.00)", ha="center", fontsize=5.8, color=INK2)
    ax.legend(fontsize=5.8, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.04), handlelength=1.0, columnspacing=0.8)
    clean(ax)
    letter(ax, "b", x=-0.2, y=1.12)
    cases = {c["chrom"]: c for c in X["cases"]}
    for k, ch in enumerate(("chr6", "chr2")):
        c = cases[ch]
        ax = fig.add_subplot(gs[1, k])
        case_panel(ax, c, f"WTC11 {c['chrom']}:{c['tss']:,} ({c['strand']}), {len(c['ends'])} candidate ends")
        letter(ax, "cd"[k], x=-0.14 if k == 0 else -0.2)
    save(fig, "Fig5")


# ------------------------------------------------------------------ supplementary
def figS1():
    V = J("V1_RESULT.json")["main_h1"]
    fig, axs = plt.subplots(1, 2, figsize=(5.6, 2.6), gridspec_kw={"wspace": 0.45, "left": 0.1, "right": 0.98, "top": 0.88, "bottom": 0.2})
    pr_panel(axs[0], V, [("R0", "evidence rule", GRAY), ("R2", "best simple rule", LGRAY), ("model", "frozen WTC11 model", AQUA)], "H1, held-out chromosomes")
    composition(axs[1], [("evidence\nrule", V["labels_units"]["R0"]), ("best\nrule", V["labels_units"]["R2"]), ("frozen\nmodel", V["labels_units"]["model"])],
                "composition of predictions")
    letter(axs[0], "a")
    letter(axs[1], "b")
    save(fig, "FigS1")


def figS2():
    E1, H, K = J("E1_RESULT.json"), J("H1_RESULT.json"), J("K562_RESULT.json")
    rows = []
    for lab, key in (("±50 nt", "window50"), ("±200 nt", "window200"), ("start coverage ≥ 30", "cov30"), ("lncRNA-overlapping", "lnc_subset")):
        e = E1[key]
        rows.append(("WTC11 (vs 5 features)", lab, e["n_groups"], e["paired_vs_baseline"]["E3"], e["paired_vs_baseline"]["E4"]))
    for lab, key in (("main", "main"), ("±50 nt", "window50"), ("±200 nt", "window200"), ("start coverage ≥ 30", "cov30"),
                     ("strict read filters", "strict_labels"), ("three replicates", "three_replicates"), ("lncRNA-overlapping", "lnc_subset")):
        e = H[key]
        rows.append(("H1", lab, e["n_groups"], e["paired"]["E3-G8"], e["paired"]["E4-G8"]))
    for lab, key in (("main", "main"), ("±50 nt", "window50"), ("±200 nt", "window200"), ("start coverage ≥ 30", "cov30"),
                     ("coding loci included", "with_coding"), ("imatinib-treated", "imatinib")):
        e = K[key]
        rows.append(("K562", lab, e["n_groups"], None, e["paired"]["E2t-G8"]))
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 4.4), sharey=True, gridspec_kw={"wspace": 0.08, "left": 0.3, "right": 0.98, "top": 0.92, "bottom": 0.1})
    ys = np.arange(len(rows))[::-1]
    for ax, idx, col, title in ((axs[0], 3, ORANGE, "locus-level model − strongest end"), (axs[1], 4, AQUA, "learned within start − strongest end")):
        ax.axvspan(-0.05, 0.05, color=GRID, zorder=0)
        ax.axvline(0, color=INK2, lw=0.6)
        for y, r in zip(ys, rows):
            d = r[idx]
            if d is None:
                continue
            if d["ci95"]:
                ax.plot(d["ci95"], [y, y], color=col, lw=1.2)
            ax.plot(d["diff"], y, "o", color=col, ms=4, mec="white", mew=0.4, zorder=3)
        ax.set_title(title, loc="left", color=col)
        ax.set_xlim(-0.45, 0.3)
        clean(ax, "x")
        ax.set_xlabel("difference in Top-1")
    axs[0].set_yticks(ys)
    axs[0].set_yticklabels([f"{r[0]} · {r[1]} ({r[2]})" for r in rows], fontsize=6)
    save(fig, "FigS2")


def figS3():
    S, H, K = J("E1_STRATA.json")["test"], J("H1_RESULT.json")["strata_0_1_2"], J("K562_RESULT.json")["strata_0_1_2"]
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.4), gridspec_kw={"wspace": 0.35, "left": 0.07, "right": 0.98, "top": 0.85, "bottom": 0.22})
    for ax, (lab, st, ms) in zip(axs, (("WTC11", S, ("G8", "E4", "E3")), ("H1", H, ("G8", "E4", "E3")), ("K562", K, ("G8", "E2t")))):
        names = {"G8": "strongest", "E4": "learned", "E2t": "learned", "E3": "locus model"}
        x = np.arange(len(ms))
        bottom = np.zeros(len(ms))
        for cat, col in (("2+", BLUE), ("1", OBS), ("0", ORANGE)):
            v = np.array([st["top_pick"][m][cat] for m in ms])
            ax.bar(x, v, 0.6, bottom=bottom, color=col, lw=0, label={"2+": "≥ 2 molecules", "1": "1 molecule", "0": "0"}[cat])
            bottom += v
        ax.set_xticks(x)
        ax.set_xticklabels([names[m] for m in ms], fontsize=6)
        ax.set_ylim(0, 1)
        c = st["candidates"]
        ax.set_title(f"{lab}: candidates 0 / 1 / ≥ 2 = {c['0']:,} / {c['1']:,} / {c['2+']:,}", loc="left", fontsize=6.2)
        clean(ax)
    axs[0].set_ylabel("top-ranked end, by linking molecules")
    axs[0].legend(fontsize=5.8, loc="lower left", ncol=1)
    save(fig, "FigS3")


def figS4():
    import csv
    rows = list(csv.DictReader(open(os.path.join(D, "TableS3_linkage_by_submission.tsv")), delimiter="\t"))
    fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.7), gridspec_kw={"wspace": 0.4, "left": 0.09, "right": 0.98, "top": 0.88, "bottom": 0.18})
    for ax, (key, lab) in zip(axs, (("lnc", "lncRNA loci with pairing ambiguity"), ("pc", "protein-coding loci with pairing ambiguity"))):
        for r in rows:
            n, u, p = float(r[f"{key}_models"]), float(r[f"{key}_U_link"]), float(r[f"{key}_linkage_precision"])
            col = ORANGE if r["submission"].startswith("Bambu") else BLUE if r["submission"].startswith("Spectra") else GRAY
            ax.scatter(n, u, s=18 + 60 * p, color=col, alpha=0.85, lw=0, zorder=3)
            if r["submission"].startswith(("Bambu", "Spectra", "Iso_IB")):
                ax.text(n * 1.06, u, r["submission"].split(" (")[0], fontsize=5.8, va="center")
        ax.set_xscale("log")
        ax.set_yscale("log")
        import matplotlib.ticker as mt
        fmt = mt.FuncFormatter(lambda v, _: f"{v:,.0f}" if v < 1000 else f"{v / 1000:g}k")
        for a in (ax.xaxis, ax.yaxis):
            a.set_major_locator(mt.LogLocator(base=10, subs=(1, 2, 5)))
            a.set_major_formatter(fmt)
            a.set_minor_formatter(mt.NullFormatter())
        xs = [float(r[f"{key}_models"]) for r in rows]
        ax.set_xlim(min(xs) / 1.4, max(xs) * 2.2)
        ax.set_xlabel("reported multi-exon models")
        ax.set_ylabel("molecule-confirmed models")
        ax.set_title(lab, loc="left")
        clean(ax, "both")
    save(fig, "FigS4")


def figS5():
    """Depth sensitivity of the molecule labels (post hoc C): down-sampling, pooled replicates, relative labels."""
    C = J("ACD_RESULT.json")["C"]
    sets = (("WTC11 · PacBio", "WTC11", "E4", "E3"), ("H1 · PacBio", "H1", "E4", "E3"), ("K562 · TIF-Seq2", "K562", "E2t", "V1"))
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.7), sharey=True,
                            gridspec_kw={"wspace": 0.12, "left": 0.08, "right": 0.99, "top": 0.8, "bottom": 0.24})
    for ax, (title, key, learn, locus) in zip(axs, sets):
        R = C[key]
        xs, labs = [], []
        cols = [("G8-random", "strongest end − random", BLUE), (f"{learn}-G8", "learned within start − strongest end", AQUA),
                (f"{locus}-G8", "locus-level model − strongest end", ORANGE)]
        pos = [("0.25", "25%"), ("0.5", "50%"), ("full", "100%")]
        if "C1b_pooled" in R:
            pos.append(("pooled", "pooled\nreplicates"))
        pos.append(("rel", "relative\nlabels"))
        ax.axhspan(-0.05, 0.05, color=GRID, zorder=0)
        ax.axhline(0, color=INK2, lw=0.6)
        for j, (k, lab, col) in enumerate(cols):
            pts = []
            for i, (pk, _) in enumerate(pos):
                x = i + (j - 1) * 0.16
                if pk in ("0.25", "0.5"):
                    a = R["C1"][pk]["summary"][k]
                    v, lo, hi = a["mean"], a["p2_5"], a["p97_5"]
                else:
                    src = R["full"] if pk == "full" else R["C1b_pooled"] if pk == "pooled" else R["C2"]["frac0.1_cov30"]
                    d = src["paired"][k]
                    v, (lo, hi) = d["diff"], d["ci95"]
                ax.plot([x, x], [lo, hi], color=col, lw=1.1, zorder=2)
                ax.plot(x, v, "o", color=col, ms=3.8, mec="white", mew=0.4, zorder=3, label=lab if (i == 0 and key == "WTC11") else None)
                if pk in ("0.25", "0.5", "full"):
                    pts.append((x, v))
            ax.plot([p[0] for p in pts], [p[1] for p in pts], color=col, lw=0.7, alpha=0.6, zorder=1)
        ax.set_xticks(range(len(pos)))
        ax.set_xticklabels([p[1] for p in pos], fontsize=5.8)
        n = [R["C1"]["0.25"]["summary"]["n_groups_mean"], R["C1"]["0.5"]["summary"]["n_groups_mean"], R["full"]["n_groups"]]
        ax.set_title(f"{title}\ngroups: {n[0]:.0f} / {n[1]:.0f} / {n[2]} at 25 / 50 / 100%", loc="left", fontsize=6.2)
        ax.set_xlabel("label depth", fontsize=6.2)
        clean(ax)
    axs[0].set_ylabel("Top-1 difference")
    fig.legend(*axs[0].get_legend_handles_labels(), fontsize=6, ncol=3, loc="upper center", bbox_to_anchor=(0.53, 1.0), frameon=False)
    save(fig, "FigS5")


if __name__ == "__main__":
    D, OUT = sys.argv[1], sys.argv[2]
    os.makedirs(OUT, exist_ok=True)
    for f in (fig1, fig2, fig3, fig4, fig5, figS1, figS2, figS3, figS4, figS5):
        f()
        print("ok", f.__name__, flush=True)
