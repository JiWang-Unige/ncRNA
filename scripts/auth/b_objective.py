#!/usr/bin/env python3
"""AUTH post hoc analysis B (docs/auth/b/PLAN_B.md, frozen 2026-12-04T09:57:39Z, sha256 cf026017...).  The test sets
have been read before, so this is post hoc; models are fitted on the training chromosomes and frozen before the single
test run.

Training objective x model form x model family on the same candidates and the same 18 AUTH features:
  objective  LOC  locus label, true vs rest (label 2 vs labels 0 + 1; AUTH's 'true vs rest' model)  [deviation 1]
             LOCtw  label 2 vs 0, label 1 left out (the published AUTH model, E3); global form only  [deviation 1]
             END  both ends within 100 nt of one truth lncRNA transcript vs the rest  [deviation 1]
             MOL  molecule label (E1 groups: >= 2 linking reads vs the other kept candidates of the group)
  form       G    global classifier (LOC / END: all candidates as AUTH; MOL: the candidates of the E1 groups)
             W    within-start ranking (kept candidates, starts with >= 1 positive and >= 1 negative)
  family     lin  L2 logistic (auth_lib.fit) / conditional logit (e1_dev.fit_clogit), C = 1
             gbm  LightGBM binary / lambdarank, fixed hyperparameters (b_gbm.py, env panagram_dirs)
Common-population variant (WTC11, reported only): every model trained on the candidates of the 688 MOL groups.
Data: WTC11 (AUTH candidates and features, main) and H1 (v1 candidates, normalised features, replication).
Evaluation (once): pairing Top-1 on the E1 (261) / E1-H1 (153) test groups, paired 1 Mb block bootstrap (2,000, seed 0);
locus-level task with the AUTH pipeline, precision (known) at the smallest q whose pooled recall reaches R0's test recall.
  b_objective.py --part prep     training arrays with labels, test features without labels -> outputs/AUTH_B/data
  b_objective.py --part check    final linear models + linear LOCO (training chromosomes only)
  ~/envs/panagram_dirs/bin/python b_gbm.py --ds wtc11|h1     LightGBM LOCO, final models, test scores
  b_objective.py --part diag     LOCO diagnostics of all models -> outputs/AUTH_B/CHECK.json
  b_objective.py --part freeze   -> outputs/AUTH_B/FROZEN
  b_objective.py --part run      -> outputs/AUTH_B/RESULT.json (once)
"""
import argparse
import glob
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import acd_posthoc as ACD                  # noqa: E402  (summarise / tx_ends / block weights; opens the test chromosomes)
import auth_lib as A                       # noqa: E402
import e1_dev as ED                        # noqa: E402
import e1_labels as EL                     # noqa: E402
import e1h1 as H                           # noqa: E402
import v1_lib as V                         # noqa: E402

ROOT = A.ROOT
AUTH_OUT = f"{ROOT}/outputs/AUTH"
OUT = f"{ROOT}/outputs/AUTH_B"
DATA, OOF, MOD, SCO = f"{OUT}/data", f"{OUT}/oof", f"{OUT}/models", f"{OUT}/scores"
CHECK, FROZEN, RESULT = f"{OUT}/CHECK.json", f"{OUT}/FROZEN", f"{OUT}/RESULT.json"
OBJ, FORMS, FAMS = ("loc", "end", "mol"), ("G", "W"), ("lin", "gbm")
LABEL = {"loc": "LOC", "end": "END", "mol": "MOL", "loctw": "LOCtw"}
COMBOS = tuple((o, f) for o in OBJ for f in FORMS) + (("loctw", "G"),)      # PLAN_B_DEVIATION_1
TXW = 100
QS = tuple(round(0.05 + 0.01 * i, 2) for i in range(96))
SIG = A.FI["log_quant_signal"]
DS = {"wtc11": {"train": tuple(A.TRAIN), "test": tuple(A.TEST), "lab": f"{EL.OUT}/labels", "lab_test": f"{EL.OUT}/labels_test",
                "truth": AUTH_OUT, "n_mol_train": 688, "n_test": 261},
      "h1": {"train": tuple(V.TRAIN), "test": tuple(V.H1_TEST), "lab": f"{H.OUT}/labels", "lab_test": f"{H.OUT}/labels_test",
             "truth": f"{V.OUTV}/h1", "n_mol_train": 282, "n_test": 153}}
REQUIRED = ("scripts/auth/b_objective.py", "scripts/auth/b_gbm.py", "scripts/auth/acd_posthoc.py", "scripts/auth/auth_lib.py",
            "scripts/auth/e1_dev.py", "scripts/auth/e1_labels.py", "scripts/auth/e1h1.py", "scripts/auth/v1_lib.py",
            "docs/auth/b/PLAN_B.md", "docs/auth/b/PLAN_B_DEVIATION_1.md", "outputs/AUTH_B/CHECK.json", "outputs/AUTH_B/MODELS_LIN.json",
            "outputs/AUTH/dev/MODEL.json", "outputs/AUTH_E1/dev/MODEL_E1.json", "outputs/AUTH_E1H1/dev/MODEL.json")


def name(obj, form, fam, cp=False):
    return f"{'cp:' if cp else ''}{LABEL[obj]}-{form}-{fam}"


def masks_of(T, obj, form, cp=False):
    return T[f"{'w' if form == 'W' else 'g'}_{obj}{'_cp' if cp else ''}"]


# ------------------------------------------------------------------ data
_LIB = {}


def pairs(ds, c, pc):
    if ds == "wtc11":
        A.OUT = AUTH_OUT
        return dict(A.build_pairs(c, pc[c]))
    if "h1" not in _LIB:
        _LIB["h1"] = V.check_values()["h1"]["cage_lib_tags"]
    return V.load_pairs("h1", c, pc, _LIB["h1"])


def load_labels(path, P):
    L = dict(np.load(path))
    for k in ("strand", "row", "tss", "endpos"):
        assert np.array_equal(L[k], P[k]), (path, k)
    assert np.array_equal(L["keep"], P["X"][:, A.FI["pc_same"]] == 0), path
    return L


def tx_match(P, tx, w=TXW):
    """Both ends within w of the 5' / 3' end of one truth lncRNA transcript on the same strand (plan section 2, END)."""
    out = np.zeros(len(P["s"]), bool)
    for k, st in enumerate(A.STR):
        t = tx[st]
        if not len(t):
            continue
        t = t[np.argsort(t[:, 0], kind="stable")]
        sel = np.nonzero(P["strand"] == k)[0]
        u, inv = np.unique(P["tss"][sel], return_inverse=True)
        for j, s0 in enumerate(u):
            lo, hi = np.searchsorted(t[:, 0], s0 - w, "left"), np.searchsorted(t[:, 0], s0 + w, "right")
            if lo == hi:
                continue
            rows = sel[inv == j]
            out[rows] = (np.abs(P["endpos"][rows][:, None] - t[lo:hi, 1][None, :]) <= w).any(1)
    return out


def both_classes(key, y, m):
    """Rows in m whose start has >= 1 positive and >= 1 negative among the rows in m."""
    out = np.zeros(len(key), bool)
    idx = np.nonzero(m)[0]
    if not len(idx):
        return out
    u, inv = np.unique(key[idx], return_inverse=True)
    pos = np.bincount(inv, weights=(y[idx] == 1).astype(float), minlength=len(u))
    neg = np.bincount(inv, weights=(y[idx] == 0).astype(float), minlength=len(u))
    ok = (pos > 0) & (neg > 0)
    out[idx[ok[inv]]] = True
    return out


def prep():
    t0 = time.time()
    for d in (DATA, OOF, MOD, SCO):
        os.makedirs(d, exist_ok=True)
    summary = {}
    for ds, cfg in DS.items():
        pc = A.v41_pc(cfg["train"] + cfg["test"])
        cols = {k: [] for k in ("X", "key", "chrom", "rank", "keep", "label", "y_loc", "y_loctw", "y_end", "y_mol", "tx")}
        n_mol = 0
        for ci, c in enumerate(cfg["train"]):
            P = pairs(ds, c, pc)
            L = load_labels(f"{cfg['lab']}/{c}.npz", P)
            tx, _ = ACD.tx_ends(c, cfg["truth"])
            txm = tx_match(P, tx)
            lab = P["label"]
            y_loc = (lab == 2).astype(np.int8)
            y_loctw = np.where(lab == 2, 1, np.where(lab == 0, 0, -1)).astype(np.int8)
            y_end = txm.astype(np.int8)
            y_mol = np.full(len(lab), -1, np.int8)
            gs = EL.groups(L, 100)
            n_mol += len(gs)
            for g in gs:
                y_mol[g] = (L["link100"][g] >= EL.MIN_LINK).astype(np.int8)
            for k, v in (("X", P["X"]), ("key", ci * 10 ** 10 + P["strand"].astype(np.int64) * 10 ** 9 + P["row"]),
                         ("chrom", np.full(len(lab), ci, np.int16)), ("rank", P["rank"]), ("keep", L["keep"]), ("label", lab),
                         ("y_loc", y_loc), ("y_loctw", y_loctw), ("y_end", y_end), ("y_mol", y_mol), ("tx", txm)):
                cols[k].append(v)
            print(ds, c, len(lab), "groups", len(gs), "tx+", int(txm.sum()), flush=True)
        T = {k: np.concatenate(v) for k, v in cols.items()}
        assert n_mol == cfg["n_mol_train"], (ds, n_mol)
        key, keep = T["key"], T["keep"]
        cp = T["y_mol"] != -1
        T["cp"] = cp
        for obj in OBJ + ("loctw",):
            y = T[f"y_{obj}"]
            T[f"g_{obj}"] = y != -1
            T[f"g_{obj}_cp"] = cp & (y != -1)
            if obj != "loctw":
                T[f"w_{obj}"] = both_classes(key, y, keep & (y != -1))
                T[f"w_{obj}_cp"] = both_classes(key, y, cp & keep & (y != -1))
        assert np.array_equal(T["w_mol"], T["g_mol"]) and np.array_equal(T["g_mol"], cp)
        np.savez(f"{DATA}/train_{ds}.npz", **T)
        # test: features and identifiers only (no labels are read here)
        tc = {"X": [], "key": [], "chrom": []}
        nper = []
        for ci, c in enumerate(cfg["test"]):
            P = pairs(ds, c, pc)
            tc["X"].append(P["X"])
            tc["key"].append(ci * 10 ** 10 + P["strand"].astype(np.int64) * 10 ** 9 + P["row"])
            tc["chrom"].append(np.full(len(P["s"]), ci, np.int16))
            nper.append(len(P["s"]))
        np.savez(f"{DATA}/test_{ds}.npz", **{k: np.concatenate(v) for k, v in tc.items()}, n_per_chrom=np.array(nper))
        s = {"rows": int(len(key)), "starts": int(len(np.unique(key))), "mol_groups": n_mol, "tx_match": int(T["tx"].sum())}
        for obj, form in COMBOS:
            y = T[f"y_{obj}"]
            for suf in ("", "_cp"):
                for f in ("g" if form == "G" else "w",):
                    m = T[f"{f}_{obj}{suf}"]
                    s[f"{f}_{obj}{suf}"] = {"rows": int(m.sum()), "pos": int((y[m] == 1).sum()),
                                            "starts": int(len(np.unique(key[m])))}
        summary[ds] = s
        print(ds, json.dumps(s), flush=True)
    summary["seconds"] = round(time.time() - t0, 1)
    json.dump(summary, open(f"{OUT}/PREP.json", "w"), indent=1)


# ------------------------------------------------------------------ linear models
def group_list(T, m):
    """Within-start groups in e1_labels.groups order (start key ascending, rows ascending)."""
    idx = np.nonzero(m)[0]
    o = np.argsort(T["key"][idx], kind="stable")
    idx = idx[o]
    cut = np.nonzero(np.diff(T["key"][idx]))[0] + 1
    return np.split(idx, cut)


def fit_lin(T, obj, form, m):
    y = T[f"y_{obj}"]
    if form == "G":
        return A.fit(T["X"][m], y[m] == 1)
    return ED.fit_clogit([{"X": T["X"][g], "y": y[g] == 1} for g in group_list(T, m)], tuple(A.FEATURES))


def score_lin(M, X):
    return ED.score_clogit(M, {"X": X}) if "cols" in M else A.logit(M, X)


_T = {}


def train(ds):
    if ds not in _T:
        _T[ds] = dict(np.load(f"{DATA}/train_{ds}.npz"))
    return _T[ds]


def loco_task(args):
    ds, obj, form, h = args
    T = train(ds)
    m = masks_of(T, obj, form) & (T["chrom"] != h)
    M = fit_lin(T, obj, form, m)
    sel = T["chrom"] == h
    return ds, name(obj, form, "lin"), h, score_lin(M, T["X"][sel])


def check(procs):
    t0 = time.time()
    models = {}
    for ds, cfg in DS.items():
        T = train(ds)
        for cp in ((False, True) if ds == "wtc11" else (False,)):
            for obj, form in COMBOS:
                models[f"{ds}/{name(obj, form, 'lin', cp)}"] = fit_lin(T, obj, form, masks_of(T, obj, form, cp))
        print(ds, "final linear models", round(time.time() - t0), flush=True)
    # reproduction of the frozen models (plan section 3)
    auth = json.load(open(f"{AUTH_OUT}/dev/MODEL.json"))
    e4w = json.load(open(f"{EL.OUT}/dev/MODEL_E1.json"))["E4"]
    e4h = json.load(open(f"{H.OUT}/dev/MODEL.json"))["E4"]
    rep = {}
    for key, ref in (("wtc11/LOC-G-lin", auth["true_vs_rest"]), ("wtc11/LOCtw-G-lin", auth["true_vs_wrong"]),
                     ("wtc11/MOL-W-lin", e4w), ("h1/MOL-W-lin", e4h)):
        M = models[key]
        dev = max(float(np.max(np.abs(np.asarray(M[k]) - np.asarray(ref[k])))) for k in ("mu", "sd", "w"))
        rep[key] = dev
        assert dev < 1e-8, (key, dev)
    json.dump({"models": models, "reproduction_max_abs_diff": rep,
               "created": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}, open(f"{OUT}/MODELS_LIN.json", "w"), indent=1)
    print("reproduction", rep, flush=True)
    tasks = [(ds, obj, form, h) for ds, cfg in DS.items() for obj, form in COMBOS for h in range(len(cfg["train"]))]
    tasks.sort(key=lambda t: t[2] != "W")          # the slow conditional logits first
    oof = {ds: {name(o, f, "lin"): np.full(len(train(ds)["key"]), np.nan) for o, f in COMBOS} for ds in DS}
    with Pool(procs) as pool:
        for ds, nm, h, sc in pool.imap_unordered(loco_task, tasks):
            oof[ds][nm][train(ds)["chrom"] == h] = sc
    for ds in DS:
        assert all(np.isfinite(v).all() for v in oof[ds].values())
        np.savez(f"{OOF}/lin_{ds}.npz", **oof[ds])
    print("linear LOCO done", round(time.time() - t0), flush=True)


# ------------------------------------------------------------------ LOCO diagnostics (training chromosomes)
def top1_groups(T, m, y, score):
    gl = group_list(T, m)
    return float(np.mean([y[g][int(np.argmax(score[g]))] == 1 for g in gl])) if gl else None


def diag():
    out = {"prep": json.load(open(f"{OUT}/PREP.json"))}
    for ds in DS:
        T = train(ds)
        lin = dict(np.load(f"{OOF}/lin_{ds}.npz"))
        gbm = dict(np.load(f"{OOF}/gbm_{ds}.npz"))
        res = {}
        for obj, form in COMBOS:
            y = T[f"y_{obj}"]
            m = masks_of(T, obj, form)
            for fam, src in (("lin", lin), ("gbm", gbm)):
                nm = name(obj, form, fam)
                s = src[nm]
                own = A.auc(s[m], y[m] == 1) if form == "G" else top1_groups(T, m, y, s)
                res[nm] = {"own_metric": "AUC" if form == "G" else "Top-1 (own labels)", "own": own,
                           "mol_top1": top1_groups(T, T["g_mol"], T["y_mol"], s)}
        flags = {}
        for obj, form in COMBOS:
            a, b = res[name(obj, form, "gbm")]["own"], res[name(obj, form, "lin")]["own"]
            flags[name(obj, form, "gbm")] = bool(a < b - 0.05)
        mol_rand = float(np.mean([T["y_mol"][g].mean() for g in group_list(T, T["g_mol"])]))
        g8 = top1_groups(T, T["g_mol"], T["y_mol"], T["X"][:, SIG] - 1e-6 * T["rank"])
        out[ds] = {"loco": res, "gbm_more_than_0.05_below_linear": flags, "mol_random": mol_rand,
                   "mol_G8": g8, "gbm_info": json.load(open(f"{OUT}/gbm_{ds}.json"))}
        print(ds, json.dumps({k: (round(v["own"], 3), round(v["mol_top1"], 3)) for k, v in res.items()}), flush=True)
    out["created"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    json.dump(out, open(CHECK, "w"), indent=1, default=float)


# ------------------------------------------------------------------ freeze
def frozen_files():
    files = list(REQUIRED) + ["outputs/AUTH_B/PREP.json"]
    for pat in ("data/*.npz", "oof/*.npz", "models/*.txt", "scores/*.npz", "gbm_*.json"):
        files += sorted(os.path.relpath(p, ROOT) for p in glob.glob(f"{OUT}/{pat}"))
    return files


def freeze():
    assert not os.path.exists(FROZEN), "already frozen"
    assert not os.path.exists(RESULT)
    fz = {p: A.sha256(f"{ROOT}/{p}") for p in frozen_files()}
    json.dump({"frozen_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "files": fz}, open(FROZEN, "x"), indent=1)
    print(len(fz), "files frozen")


def check_frozen():
    assert os.path.exists(FROZEN), "outputs/AUTH_B/FROZEN missing"
    fz = json.load(open(FROZEN))["files"]
    assert set(fz) == set(frozen_files()), set(fz) ^ set(frozen_files())
    bad = [p for p, h in fz.items() if A.sha256(f"{ROOT}/{p}") != h]
    assert not bad, f"differs from the frozen version: {bad}"
    assert not os.path.exists(RESULT), "B has already been run once (outputs/AUTH_B/RESULT.json exists)"
    return fz


# ------------------------------------------------------------------ run (once)
def model_names(ds):
    nm = [name(o, f, fa) for o, f in COMBOS for fa in FAMS]
    if ds == "wtc11":
        nm += [name(o, f, fa, True) for o, f in COMBOS for fa in FAMS]
    return nm


def test_scores(ds, P, pc):
    """{chrom: {method: scores of every candidate}} for the frozen linear and LightGBM models, G8 and the frozen E3 / E4."""
    cfg = DS[ds]
    lin = json.load(open(f"{OUT}/MODELS_LIN.json"))["models"]
    gz = dict(np.load(f"{SCO}/gbm_{ds}.npz"))
    te = dict(np.load(f"{DATA}/test_{ds}.npz"))
    off = np.concatenate([[0], np.cumsum(te["n_per_chrom"])])
    if ds == "wtc11":
        e3 = json.load(open(f"{AUTH_OUT}/dev/MODEL.json"))["true_vs_wrong"]
        e4 = json.load(open(f"{EL.OUT}/dev/MODEL_E1.json"))["E4"]
    else:
        e3 = json.load(open(f"{V.OUTV}/dev/MODEL_V1.json"))["true_vs_wrong"]
        e4 = json.load(open(f"{H.OUT}/dev/MODEL.json"))["E4"]
    S = {}
    for ci, c in enumerate(cfg["test"]):
        X = P[c]["X"]
        assert np.array_equal(X, te["X"][off[ci]:off[ci + 1]]), (ds, c)       # the scored rows are these candidates
        sc = {"G8": X[:, SIG] - 1e-6 * P[c]["rank"], "E3": A.logit(e3, X), "E4": ED.score_clogit(e4, {"X": X})}
        for nm in model_names(ds):
            sc[nm] = score_lin(lin[f"{ds}/{nm}"], X) if nm.endswith("-lin") else gz[nm][off[ci]:off[ci + 1]]
            assert np.isfinite(sc[nm]).all(), (ds, nm)
        S[c] = sc
    return S


def pairing(ds, P, S):
    cfg = DS[ds]
    G = []
    D = {}
    for c in cfg["test"]:
        L = load_labels(f"{cfg['lab_test']}/{c}.npz", P[c])
        for g in EL.groups(L, 100):
            G.append({"g": g, "y": L["link100"][g] >= EL.MIN_LINK, "chrom": c, "s": int(P[c]["s"][g[0]])})
        D[c] = {"score": S[c]}
    methods = ["G8", "E3", "E4"] + model_names(ds)
    prs = [(m, "G8") for m in model_names(ds)] + [("G8", "random"), ("E3", "G8"), ("E4", "G8")]
    for cp in ((False, True) if ds == "wtc11" else (False,)):
        for fa in FAMS:
            n = lambda o, f: name(o, f, fa, cp)                                  # noqa: E731
            prs += [(n("mol", "G"), n("loc", "G")), (n("mol", "W"), n("loc", "W")), (n("end", "G"), n("loc", "G")),
                    (n("end", "W"), n("loc", "W")), (n("loc", "W"), n("loc", "G")), (n("mol", "W"), n("mol", "G")),
                    (n("end", "W"), n("end", "G")), (n("mol", "G"), n("loctw", "G")), (n("loc", "G"), n("loctw", "G")),
                    (n("end", "G"), n("loctw", "G"))]
        for o, f in COMBOS:
            prs.append((name(o, f, "gbm", cp), name(o, f, "lin", cp)))
    res = ACD.summarise(G, D, methods, prs, cfg["test"])
    assert res["n_groups"] == cfg["n_test"], res["n_groups"]
    return res


def locus(ds, P, S, pc):
    cfg = DS[ds]
    chroms = cfg["test"]
    if ds == "wtc11":
        A.OUT = AUTH_OUT
    else:
        V.use("h1")
    obs = A.observed(chroms)
    bid = A.block_ids(chroms, {c: ACD.LEN[c] for c in chroms})
    W = A.boot_weights(len(bid))
    methods = model_names(ds) + ["E3"]
    ts_by, ocv_by, acc, curves = {}, {}, {m: {} for m in methods}, {m: {} for m in methods}
    res = {m: {} for m in methods + ["R0"]}
    starts = {m: {} for m in methods + ["R0"]}
    for c in chroms:
        ts = A.load_truth(c)["ts"]
        ocv = A.obs_cover(obs[c])
        ts_by[c], ocv_by[c] = ts, ocv
        a0 = A.method_units(P[c], "R0")
        res["R0"][c] = A.score_units(P[c], a0, ts, ocv)
        starts["R0"][c] = P[c]["s"][a0]
        for m in methods:
            acc[m][c] = A.method_units(P[c], "model", score=S[c][m], q=1.0)
            curves[m][c] = A.q_curve(P[c], acc[m][c], ts, ocv, QS)
        print(ds, "locus", c, flush=True)
    r0 = A.metrics([res["R0"][c] for c in chroms])
    ref = (json.load(open(f"{AUTH_OUT}/RESULT.json"))["main"]["pooled"]["R0"]["recall"] if ds == "wtc11"
           else json.load(open(f"{V.OUTV}/RESULT_V1.json"))["main_h1"]["pooled"]["R0"]["recall"])
    assert abs(r0["recall"] - ref) < 1e-12, (ds, r0["recall"], ref)
    rstar = r0["recall"]
    op, curve_tab = {}, {}
    for m in methods:
        pooled = [A.metrics([curves[m][c][qi] for c in chroms]) for qi in range(len(QS))]
        ok = [qi for qi, x in enumerate(pooled) if x["recall"] is not None and x["recall"] >= rstar - 1e-12]
        qi = ok[0] if ok else len(QS) - 1
        op[m] = {"q": QS[qi], "reached": bool(ok)}
        curve_tab[m] = {str(QS[i]): {"recall": pooled[i]["recall"], "prec_known": pooled[i]["prec_known"]}
                        for i in range(0, len(QS), 5)}
        for c in chroms:
            a = A.top_q(acc[m][c], QS[qi])
            res[m][c] = A.score_units(P[c], a, ts_by[c], ocv_by[c])
            starts[m][c] = P[c]["s"][a]
    Tb = {m: A.block_table(res[m], ts_by, starts[m], bid) for m in res}
    out = {"r_star_R0_recall": rstar, "R0": r0, "operating_point": op, "curves_every_0.05": curve_tab,
           "pooled": {m: A.metrics([res[m][c] for c in chroms]) for m in res},
           "ci95": {m: {k: np.nanpercentile(v, [2.5, 97.5]).tolist() for k, v in A.boot_metrics(W, Tb[m]).items()} for m in res}}
    prs = []
    for cp in ((False, True) if ds == "wtc11" else (False,)):
        for fa in FAMS:
            n = lambda o, f: name(o, f, fa, cp)                                  # noqa: E731
            prs += [(n("loc", "G"), n("mol", "G")), (n("loc", "G"), n("mol", "W")), (n("loc", "G"), n("end", "G")),
                    (n("loc", "G"), n("loc", "W")), (n("loctw", "G"), n("mol", "G")), (n("loctw", "G"), n("mol", "W"))]
    prs += [(m, "R0") for m in methods]
    out["paired"] = {f"{a}-{b}": A.paired(W, Tb[a], Tb[b]) for a, b in prs}
    return out


def first_match(rows):
    hit = [k for k, ok in rows if ok]
    return {"verdict": hit[0] if hit else "UNCLEAR", "all_rows_met": hit}


def verdicts(pr, lo):
    p = pr["paired"]

    def ci(a, b="G8"):
        return p[f"{a}-{b}"]["ci95"]
    lw, mg = ci("LOC-W-lin"), ci("MOL-G-lin")
    b1 = first_match([("OBJECTIVE", lw[1] < 0 and mg[0] > -0.05), ("FORM", lw[0] > -0.05 and mg[1] < 0),
                      ("BOTH", lw[1] < 0 and mg[1] < 0)])
    b1["numbers"] = {k: p[k] for k in ("LOC-W-lin-G8", "MOL-G-lin-G8", "MOL-G-lin-LOC-G-lin", "MOL-W-lin-LOC-W-lin",
                                        "LOC-W-lin-LOC-G-lin", "MOL-W-lin-MOL-G-lin", "LOC-G-lin-G8", "LOCtw-G-lin-G8",
                                        "MOL-G-lin-LOCtw-G-lin", "LOC-G-lin-LOCtw-G-lin")}
    lg = p["LOC-G-gbm-G8"]
    mw = p["MOL-W-gbm-G8"]
    b2 = {"deficit_not_linear_only": bool(lg["ci95"][1] < 0),
          **first_match([("GAIN", mw["diff"] >= 0.05 and mw["ci95"][0] > 0), ("SMALL", mw["ci95"][1] < 0.05)]),
          "numbers": {k: p[k] for k in ("LOC-G-gbm-G8", "LOC-W-gbm-G8", "MOL-W-gbm-G8", "MOL-G-gbm-G8", "MOL-W-gbm-MOL-W-lin",
                                        "LOCtw-G-gbm-G8", "END-G-gbm-G8")}}
    eg = ci("END-G-lin")
    b3 = first_match([("RESTORED", eg[0] > -0.05), ("DEFICIT", eg[1] < 0)])
    b3["numbers"] = {k: p[k] for k in ("END-G-lin-G8", "END-G-lin-LOC-G-lin", "END-W-lin-G8")}
    q = lo["paired"]
    d1, d2 = q["LOC-G-lin-MOL-G-lin"]["prec_known"], q["LOC-G-lin-MOL-W-lin"]["prec_known"]
    b4 = first_match([("TRADEOFF", d1["ci95"][0] > 0 and d2["ci95"][0] > 0), ("NO_COST", d1["ci95"][1] < 0.05 and d2["ci95"][1] < 0.05)])
    b4["numbers"] = {k: q[k] for k in ("LOC-G-lin-MOL-G-lin", "LOC-G-lin-MOL-W-lin", "LOCtw-G-lin-MOL-G-lin", "LOCtw-G-lin-MOL-W-lin")}
    b4["reached"] = {m: lo["operating_point"][m] for m in ("LOC-G-lin", "LOCtw-G-lin", "MOL-G-lin", "MOL-W-lin")}
    return {"B1": b1, "B2": b2, "B3": b3, "B4": b4}


def run():
    t0 = time.time()
    fz = check_frozen()
    with open(f"{OUT}/run_attempts.log", "a") as fh:
        fh.write(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()) + " --part run started\n")
    ACD.lengths()
    out = {"plan": "docs/auth/b/PLAN_B.md", "frozen_utc": json.load(open(FROZEN))["frozen_utc"], "n_frozen": len(fz),
           "check": json.load(open(CHECK))}
    e1res = json.load(open(f"{EL.OUT}/RESULT_E1.json"))["main"]
    h1res = json.load(open(H.RESULT))["main"]
    for ds, cfg in DS.items():
        pc = A.v41_pc(cfg["test"])
        P = {c: pairs(ds, c, pc) for c in cfg["test"]}
        S = test_scores(ds, P, pc)
        pr = pairing(ds, P, S)
        ref = e1res if ds == "wtc11" else h1res
        for m in ("E3", "E4"):
            assert abs(pr["top1"][m] - ref["top1"][m]) < 1e-12, (ds, m)
        if ds == "h1":
            assert abs(pr["top1"]["G8"] - ref["top1"]["G8"]) < 1e-12
        same = (("LOCtw-G-lin", "E3"), ("MOL-W-lin", "E4")) if ds == "wtc11" else (("MOL-W-lin", "E4"),)
        pr["reproduces_frozen"] = {f"{a}={b}": pr["top1"][a] == pr["top1"][b] for a, b in same}
        print(ds, "pairing", {m: round(v, 3) for m, v in pr["top1"].items()}, flush=True)
        json.dump({**out, f"{ds}_pairing": pr}, open(f"{OUT}/partial_{ds}.json", "w"), indent=1, default=float)
        lo = locus(ds, P, S, pc)
        out[ds] = {"pairing": pr, "locus": lo, "verdicts": verdicts(pr, lo)}
        print(ds, json.dumps({k: v["verdict"] for k, v in out[ds]["verdicts"].items() if "verdict" in v}), flush=True)
    out["seconds"] = round(time.time() - t0, 1)
    json.dump(out, open(RESULT, "x"), indent=1, default=float)
    print(json.dumps({ds: {k: v.get("verdict", v.get("deficit_not_linear_only")) for k, v in out[ds]["verdicts"].items()}
                      for ds in DS}, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", required=True, choices=["prep", "check", "diag", "freeze", "run"])
    ap.add_argument("--procs", type=int, default=8)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    {"prep": prep, "check": lambda: check(a.procs), "diag": diag, "freeze": freeze, "run": run}[a.part]()


if __name__ == "__main__":
    main()
