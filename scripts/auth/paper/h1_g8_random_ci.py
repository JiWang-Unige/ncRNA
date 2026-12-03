#!/usr/bin/env python3
"""Post hoc (2026-12-04, mock review): paired 1-Mb block-bootstrap CI (2,000, seed 0) of Top-1 for the strongest-end rule
(G8) minus random choice (expected value per group) on the 153 eligible H1 test groups.  Frozen labels; no refit.
  h1_g8_random_ci.py -> outputs/AUTH/paper/H1_G8_RANDOM.json
"""
import json
import os
import sys

import numpy as np

R = os.path.expanduser("~/ncrna-annot")
sys.path.insert(0, f"{R}/scripts/auth")
sys.path.insert(0, f"{R}/scripts/auth/paper")
import paper_posthoc2 as P                 # noqa: E402  (calls A.open_test())
import auth_lib as A                       # noqa: E402
import e1_labels as EL                     # noqa: E402
import v1_lib as V                         # noqa: E402,F401
import e1h1 as EH                          # noqa: E402

Pall = EH.load_all(EH.TEST)
SIG = A.FI["log_quant_signal"]
G = []
for c in EH.TEST:
    L = dict(np.load(f"{EH.OUT}/labels_test/{c}.npz"))
    G += EH.groups(Pall[c], L, 100, EL.MIN_COV, c)
hits = {"G8": [], "random": []}
for g in G:
    p = int(np.argmax(g["X"][:, SIG] - 1e-6 * g["rank"]))
    hits["G8"].append(float(g["y"][p]))
    hits["random"].append(float(np.mean(g["y"])))
A.OUT = f"{R}/outputs/AUTH"
acc = P.boot(G, hits, EH.TEST)
d = acc["G8"] - acc["random"]
out = {"doc": __doc__.split("  h1_g8")[0], "n_groups": len(G), "top1_G8": float(np.mean(hits["G8"])),
       "random": float(np.mean(hits["random"])), "diff": float(np.mean(hits["G8"]) - np.mean(hits["random"])),
       "ci95": np.nanpercentile(d, [2.5, 97.5]).tolist(),
       "ci95_G8": np.nanpercentile(acc["G8"], [2.5, 97.5]).tolist(), "ci95_random": np.nanpercentile(acc["random"], [2.5, 97.5]).tolist()}
json.dump(out, open(f"{R}/outputs/AUTH/paper/H1_G8_RANDOM.json", "w"), indent=1)
print(json.dumps(out))
