#!/usr/bin/env python3
"""Post-hoc (2026-12-04, for the manuscript's cross-cell forest plot): paired 1 Mb block-bootstrap CIs (2,000, seed 0)
of Top-1 differences against the strongest-QuantSeq-end rule (G8) on the 261 WTC11 E1 test groups, with the frozen
E1 models and the frozen AUTH model (no refit).  Same comparisons as the pre-registered H1 (D2, D3) and K562 analyses.
  e1_g8ci_wtc11.py -> outputs/AUTH_E1/G8_CI_WTC11.json
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import auth_lib as A                       # noqa: E402
import e1_dev as ED                        # noqa: E402
import e1_labels as EL                     # noqa: E402

A.open_test()
M = json.load(open(f"{EL.OUT}/dev/MODEL_E1.json"))
AUTHM = json.load(open(f"{A.OUT}/dev/MODEL.json"))["true_vs_wrong"]
SIG = A.FI["log_quant_signal"]
METHODS = ("E0", "E1", "E2", "G8", "E3", "E4")

G = []
for c in A.TEST:
    z = np.load(f"{A.OUT}/pairs/{c}.npz")
    L = dict(np.load(f"{EL.OUT}/labels_test/{c}.npz"))
    for g in EL.groups(L, 100):
        G.append({"X": z["X"][g], "rank": z["rank"][g], "y": L["link100"][g] >= EL.MIN_LINK, "s": int(z["s"][g[0]]), "chrom": c})
hit = {m: [] for m in METHODS}
for g in G:
    sc = {"E1": ED.score_clogit(M["E1"], g), "E2": ED.score_clogit(M["E2"], g), "E4": ED.score_clogit(M["E4"], g),
          "G8": g["X"][:, SIG] - 1e-6 * g["rank"], "E3": A.logit(AUTHM, g["X"])}
    pk = {m: int(np.argmax(s)) for m, s in sc.items()}
    pk["E0"] = int(ED.pick_e0(g, M["E0_K"]))
    for m in METHODS:
        hit[m].append(bool(g["y"][pk[m]]))
bid = A.block_ids(A.TEST, {c: A.chrom_len(c) for c in A.TEST})
B = np.zeros((len(bid), 2 + len(METHODS)))
for i, g in enumerate(G):
    b = bid[(g["chrom"], (g["s"] - 1) // A.BLOCK)]
    B[b, 0] += 1
    B[b, 1] += g["y"].mean()
    for j, m in enumerate(METHODS):
        B[b, j + 2] += hit[m][i]
S = A.boot_weights(len(bid)) @ B
acc = {"random": S[:, 1] / S[:, 0], **{m: S[:, j + 2] / S[:, 0] for j, m in enumerate(METHODS)}}
top = {m: float(np.mean(v)) for m, v in hit.items()}
top["random"] = float(np.mean([g["y"].mean() for g in G]))
pairs = [("E4", "G8"), ("E3", "G8"), ("E2", "G8"), ("G8", "random"), ("E4", "E2"), ("E3", "E2")]
res = {"doc": __doc__.split("  e1_g8ci")[0], "n_groups": len(G), "top1": top,
       "ci95": {m: np.nanpercentile(v, [2.5, 97.5]).tolist() for m, v in acc.items()},
       "paired": {f"{a}-{b}": {"diff": top[a] - top[b], "ci95": np.nanpercentile(acc[a] - acc[b], [2.5, 97.5]).tolist()} for a, b in pairs}}
json.dump(res, open(f"{EL.OUT}/G8_CI_WTC11.json", "w"), indent=1)
print(json.dumps(res, indent=1))
