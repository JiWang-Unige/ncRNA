#!/usr/bin/env python3
"""Post-hoc (2026-12-03, OUTLINE section 5 item 3): 0 / 1 / >= 2 linked-read strata for the WTC11 E1 groups (training
LOCO is not redone; frozen models only).  Uses the E1 labels already written (train: outputs/AUTH_E1/labels, test:
labels_test from the one-time E1 read) and the frozen MODEL_E1.json / AUTH MODEL.json; G8 = strongest QuantSeq end.
Same summary as e1h1.strata so WTC11 and H1 can be tabulated side by side.  No verdict is re-decided.
  e1_strata_wtc11.py -> outputs/AUTH_E1/STRATA_0_1_2.json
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
METHODS = ("E0", "E2", "G8", "E3", "E4")


def groups(chroms, ldir):
    G = []
    for c in chroms:
        z = np.load(f"{A.OUT}/pairs/{c}.npz")
        L = dict(np.load(f"{ldir}/{c}.npz"))
        for g in EL.groups(L, 100):
            G.append({"X": z["X"][g], "rank": z["rank"][g], "y": L["link100"][g] >= EL.MIN_LINK, "cnt": L["link100"][g]})
    return G


def pick(g):
    return {"E0": int(ED.pick_e0(g, M["E0_K"])), "E2": int(np.argmax(ED.score_clogit(M["E2"], g))),
            "G8": int(np.argmax(g["X"][:, SIG] - 1e-6 * g["rank"])), "E3": int(np.argmax(A.logit(AUTHM, g["X"]))),
            "E4": int(np.argmax(ED.score_clogit(M["E4"], g)))}


def strata(G):
    cat = lambda x: "0" if x == 0 else "1" if x == 1 else "2+"   # noqa: E731
    cand = {"0": 0, "1": 0, "2+": 0}
    top = {m: {"0": 0, "1": 0, "2+": 0} for m in METHODS}
    hit1 = {m: [] for m in METHODS}
    for g in G:
        for x in g["cnt"]:
            cand[cat(int(x))] += 1
        pk = pick(g)
        for m in METHODS:
            top[m][cat(int(g["cnt"][pk[m]]))] += 1
            hit1[m].append(bool(g["cnt"][pk[m]] >= 1))
    n = len(G)
    return {"n_groups": n, "candidates": cand, "top_pick": {m: {k: v / n for k, v in d.items()} for m, d in top.items()},
            "top1_if_one_read_counts": {m: float(np.mean(v)) for m, v in hit1.items()},
            "random_if_one_read_counts": float(np.mean([(g["cnt"] >= 1).mean() for g in G])),
            "random": float(np.mean([g["y"].mean() for g in G]))}


res = {"doc": __doc__.split("  e1_strata")[0], "train": strata(groups(A.TRAIN, f"{EL.OUT}/labels")),
       "test": strata(groups(A.TEST, f"{EL.OUT}/labels_test"))}
json.dump(res, open(f"{EL.OUT}/STRATA_0_1_2.json", "w"), indent=1)
print(json.dumps(res["test"], indent=1))
