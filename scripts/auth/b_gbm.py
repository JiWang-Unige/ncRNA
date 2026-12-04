#!/usr/bin/env python3
"""AUTH post hoc analysis B: the LightGBM models (docs/auth/b/PLAN_B.md section 3).  Run with ~/envs/panagram_dirs
(lightgbm 4.7.0; numpy + lightgbm only, because auth_lib needs torch, which that env does not have).  Reads the arrays
written by b_objective.py --part prep; test rows are features only.

Hyperparameters fixed in the plan, no tuning: 300 trees, learning rate 0.05, 15 leaves, >= 50 rows per leaf, bagging
0.8 (every iteration), feature fraction 0.8, L2 1.0, seed 0, deterministic, row-wise, fixed thread count.
Form G = binary classifier; form W = lambdarank with the start as the query group.  Scores are raw (log-odds / ranking
scores).
  b_gbm.py --ds wtc11|h1 [--threads 8]
    LOCO on the training chromosomes (6 main models) -> outputs/AUTH_B/oof/gbm_<ds>.npz
    final models (6 main; + 6 common-population for wtc11) -> outputs/AUTH_B/models/gbm_<ds>_<name>.txt
    test scores -> outputs/AUTH_B/scores/gbm_<ds>.npz;  run info -> outputs/AUTH_B/gbm_<ds>.json
"""
import argparse
import json
import os
import time

import lightgbm as lgb
import numpy as np

ROOT = "/home/ji/ncrna-annot"
OUT = f"{ROOT}/outputs/AUTH_B"
OBJ, FORMS = ("loc", "end", "mol"), ("G", "W")
LABEL = {"loc": "LOC", "end": "END", "mol": "MOL", "loctw": "LOCtw"}
COMBOS = tuple((o, f) for o in OBJ for f in FORMS) + (("loctw", "G"),)      # PLAN_B_DEVIATION_1
PARAMS = dict(n_estimators=300, learning_rate=0.05, num_leaves=15, min_child_samples=50, subsample=0.8, subsample_freq=1,
              colsample_bytree=0.8, reg_lambda=1.0, random_state=0, deterministic=True, force_row_wise=True, verbose=-1)


def name(obj, form, cp=False):
    return f"{'cp:' if cp else ''}{LABEL[obj]}-{form}-gbm"


def mask(T, obj, form, cp=False):
    return T[f"{'w' if form == 'W' else 'g'}_{obj}{'_cp' if cp else ''}"]


def group_sizes(key):
    cut = np.nonzero(np.diff(key))[0] + 1
    sizes = np.diff(np.concatenate([[0], cut, [len(key)]]))
    assert len(sizes) == len(np.unique(key)), "rows of a start are not contiguous"
    return sizes


def fit(T, obj, form, m, threads):
    X, y = T["X"][m], (T[f"y_{obj}"][m] == 1).astype(np.int32)
    if form == "G":
        mod = lgb.LGBMClassifier(objective="binary", n_jobs=threads, **PARAMS)
        mod.fit(X, y)
    else:
        mod = lgb.LGBMRanker(objective="lambdarank", n_jobs=threads, **PARAMS)
        mod.fit(X, y, group=group_sizes(T["key"][m]))
    return mod.booster_


def score(b, X, threads):
    return b.predict(X, raw_score=True, num_threads=threads)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ds", required=True, choices=["wtc11", "h1"])
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()
    t0 = time.time()
    T = dict(np.load(f"{OUT}/data/train_{a.ds}.npz"))
    te = dict(np.load(f"{OUT}/data/test_{a.ds}.npz"))
    for d in ("oof", "models", "scores"):
        os.makedirs(f"{OUT}/{d}", exist_ok=True)
    info = {"lightgbm": lgb.__version__, "numpy": np.__version__, "params": PARAMS, "threads": a.threads, "loco_seconds": {},
            "final": {}}
    chroms = np.unique(T["chrom"])
    oof = {}
    for obj, form in COMBOS:
        nm = name(obj, form)
        m = mask(T, obj, form)
        s = np.full(len(T["key"]), np.nan)
        t1 = time.time()
        for h in chroms:
            b = fit(T, obj, form, m & (T["chrom"] != h), a.threads)
            sel = T["chrom"] == h
            s[sel] = score(b, T["X"][sel], a.threads)
        assert np.isfinite(s).all()
        oof[nm] = s
        info["loco_seconds"][nm] = round(time.time() - t1, 1)
        print(a.ds, nm, "LOCO", info["loco_seconds"][nm], "s", flush=True)
    np.savez(f"{OUT}/oof/gbm_{a.ds}.npz", **oof)
    test = {}
    for cp in ((False, True) if a.ds == "wtc11" else (False,)):
        for obj, form in COMBOS:
            nm = name(obj, form, cp)
            m = mask(T, obj, form, cp)
            b = fit(T, obj, form, m, a.threads)
            b.save_model(f"{OUT}/models/gbm_{a.ds}_{nm.replace(':', '_')}.txt")
            test[nm] = score(b, te["X"], a.threads)
            assert np.isfinite(test[nm]).all()
            info["final"][nm] = {"rows": int(m.sum()), "pos": int((T[f"y_{obj}"][m] == 1).sum()), "trees": b.num_trees()}
            print(a.ds, nm, "final", info["final"][nm], flush=True)
    np.savez(f"{OUT}/scores/gbm_{a.ds}.npz", **test)
    info["seconds"] = round(time.time() - t0, 1)
    info["created"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    json.dump(info, open(f"{OUT}/gbm_{a.ds}.json", "w"), indent=1)


if __name__ == "__main__":
    main()
