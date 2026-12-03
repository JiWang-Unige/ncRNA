#!/usr/bin/env python3
"""AUTH-G7 (docs/auth/g7/PLAN_TIF.md, 2026-12-03): how far do unlinked end measurements determine single-molecule
5'-3' pairing?  K562: starts = FANTOM5 K562 CAGE in DPI peaks (v1 rule), ends = 3'T-fill sites (GSE140912; 50-nt greedy
clusters, both replicates, pooled >= 3), truth = TIF-Seq2 molecules (GSE140912 boundary tables, UMI-collapsed counts).
Candidates: each start x the 20 nearest downstream same-strand ends within 50 kb, span >= 200 bp; main analysis drops
same-strand v41 protein-coding overlaps.  Labels (E1 rules): cov = molecules with 5' end within +-100 of the start;
n_link = of those, 3' end within +-100 of the end; supported >= 2, competing 0, group needs >= 1 of each and cov >= 10.
Methods: random, E0 (farthest of K nearest, K by LOCO), G8 (most 3'T-fill reads; ties nearest), E2t (conditional logit
on log signal, log length, end rank, log ends inside, log starts inside; C = 1), G8T (reported: most TIF 3' ends).
Verdict (test, paired 1 Mb block bootstrap 2,000, seed 0): Ta G8 - random >= +0.20 and CI low > 0; Tb E2t - G8 CI high
< +0.05.  CONSISTENT (Ta and Tb) / INCONSISTENT (E2t - G8 >= +0.10 with CI low > 0, or G8 - random CI high < +0.10) /
PARTIAL / INSUFFICIENT (test groups < 60).  Training groups < 100 -> stop before the test.
  g7_tif.py --mode dev | freeze | check | test
"""
import argparse
import gzip
import json
import math
import os
import sys
import time
from collections import defaultdict

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import auth_lib as A                       # noqa: E402
import v1_check as VC                      # noqa: E402
import v1_lib as V                         # noqa: E402

ROOT = A.ROOT
D = f"{ROOT}/data/tifseq2"
OUT = f"{ROOT}/outputs/AUTH_G7"
COND = {"ctrl": {"tif": [f"{D}/raw/GSM4190169_A-ctrl_boundary.txt.gz", f"{D}/raw/GSM4190171_B-ctrl_boundary.txt.gz"],
                 "fill": [f"{D}/raw/GSM4190170_A-ctrl.3end.bedGraph.gz", f"{D}/raw/GSM4190172_B-ctrl.3end.bedGraph.gz"]},
        "imatinib": {"tif": [f"{D}/raw/GSM4190173_A-case_boundary.txt.gz", f"{D}/raw/GSM4190175_B-case_boundary.txt.gz"],
                     "fill": [f"{D}/raw/GSM4190174_A-case.3end.bedGraph.gz", f"{D}/raw/GSM4190176_B-case.3end.bedGraph.gz"]}}
CAGE = [f"{D}/fantom5/k562_rep{i}.ctss.bed.gz" for i in (1, 2, 3)]
TRAIN, TEST = V.TRAIN, V.H1_TEST
WINDOWS = (50, 100, 200)
MIN_LINK, MIN_COV, DMAX, KN, MIN_LEN, CLUST, FILL_MIN = 2, 10, 50_000, 20, 200, 50, 3
KS = (1, 2, 3, 5, 10, 20)
FEATS = ("log_signal", "log_len", "end_rank", "log_ends_inside", "log_starts_inside")
C_L2 = 1.0
GATE_TRAIN, MIN_TEST = 100, 60
METHODS = ("E0", "G8", "E2t", "G8T")
FROZEN, RESULT = f"{OUT}/FROZEN", f"{OUT}/RESULT.json"
REQUIRED = ("scripts/auth/g7_tif.py", "scripts/auth/v1_lib.py", "scripts/auth/v1_check.py", "scripts/auth/auth_lib.py",
            "docs/auth/g7/PLAN_TIF.md", "outputs/AUTH_G7/dev/MODEL.json", "outputs/AUTH_G7/dev/DEV.json")


# ------------------------------------------------------------------ inputs
def load_tif(paths, chroms):
    """{(c, strand): (end5 sorted, end3, n)} pooled over replicates."""
    raw = defaultdict(lambda: ([], [], []))
    for p in paths:
        with gzip.open(p, "rt") as fh:
            fh.readline()
            for line in fh:
                f = line.split("\t")
                if f[0] in chroms:
                    a = raw[(f[0], f[3])]
                    a[0].append(int(f[1]))
                    a[1].append(int(f[2]))
                    a[2].append(int(f[4]))
    out = {}
    for k, (a, b, n) in raw.items():
        a, b, n = np.asarray(a, np.int64), np.asarray(b, np.int64), np.asarray(n, np.int64)
        o = np.argsort(a, kind="stable")
        out[k] = (a[o], b[o], n[o])
    return out


def load_fill(paths, chroms):
    """3'T-fill sites: {(c, strand): (kept site positions, pooled reads, all cluster positions)}; 50-nt greedy clusters,
    site = position with the most pooled reads (leftmost on ties), kept if every replicate has reads and pooled >= 3."""
    per = defaultdict(lambda: defaultdict(lambda: np.zeros(len(paths), np.int64)))
    for k, p in enumerate(paths):
        with gzip.open(p, "rt") as fh:
            for line in fh:
                f = line.split("\t")
                if f[0] not in chroms or f[0].startswith("track"):
                    continue
                v = float(f[3])
                if v == 0:
                    continue
                st = "+" if v > 0 else "-"
                for x in range(int(f[1]) + 1, int(f[2]) + 1):
                    per[(f[0], st)][x][k] += int(round(abs(v)))
    out = {}
    for key, d in per.items():
        pos = np.array(sorted(d), np.int64)
        M = np.array([d[x] for x in pos], np.int64).reshape(-1, len(paths))
        kept, sig, allc = [], [], []
        i = 0
        while i < len(pos):
            j = i
            while j + 1 < len(pos) and pos[j + 1] - pos[i] <= CLUST:
                j += 1
            pooled = M[i:j + 1].sum(1)
            site = int(pos[i + int(np.argmax(pooled))])
            allc.append(site)
            tot = M[i:j + 1].sum(0)
            if (tot > 0).all() and tot.sum() >= FILL_MIN:
                kept.append(site)
                sig.append(int(tot.sum()))
            i = j + 1
        o = np.argsort(kept, kind="stable")
        out[key] = (np.asarray(kept, np.int64)[o], np.asarray(sig, np.int64)[o], np.sort(np.asarray(allc, np.int64)))
    return out


def load_starts(chroms):
    ctss, lib = V.load_ctss(CAGE, chroms)
    peaks = V.load_dpi(chroms)
    out = {}
    for c in chroms:
        cl = VC.dpi_clusters(ctss[c], peaks[c])
        for st in "+-":
            v = sorted((x["tss"], int(sum(x["counts"]))) for x in cl if x["strand"] == st and sum(x["counts"]) >= 2)
            out[(c, st)] = np.array(v, np.int64).reshape(-1, 2)
    return out, lib


# ------------------------------------------------------------------ candidates and labels
def build(c, starts, fill, tif, pc):
    cols = defaultdict(list)
    for k, st in enumerate(A.STR):
        T = starts.get((c, st), np.zeros((0, 2), np.int64))
        P, S, ALL = fill.get((c, st), (np.zeros(0, np.int64),) * 3)
        if not len(T) or not len(P):
            continue
        Tp = T[:, 0]
        five, three, n = tif.get((c, st), (np.zeros(0, np.int64),) * 3)
        o3 = np.argsort(three, kind="stable")
        t3, c3 = three[o3], np.concatenate([[0], np.cumsum(n[o3])])
        pcv = A.cover(pc[st])
        for i, (t, tags) in enumerate(T):
            t = int(t)
            if st == "+":
                j = np.searchsorted(P, t, side="right")
                idx = [x for x in range(j, min(j + KN, len(P))) if P[x] - t <= DMAX]
            else:
                j = np.searchsorted(P, t, side="left")
                idx = [x for x in range(j - 1, max(j - KN, 0) - 1, -1) if t - P[x] <= DMAX]
            covw = {}
            for w in WINDOWS:
                lo, hi = np.searchsorted(five, t - w, "left"), np.searchsorted(five, t + w, "right")
                covw[w] = (lo, hi, int(n[lo:hi].sum()))
            for r, x in enumerate(idx):
                e_ = int(P[x])
                s, e = (t, e_) if st == "+" else (e_, t)
                if e - s + 1 < MIN_LEN:
                    continue
                if st == "+":
                    ends_in = np.searchsorted(ALL, e_, "left") - np.searchsorted(ALL, t, "right")
                    starts_in = np.searchsorted(Tp, e_, "right") - np.searchsorted(Tp, t, "right")
                else:
                    ends_in = np.searchsorted(ALL, t, "left") - np.searchsorted(ALL, e_, "right")
                    starts_in = np.searchsorted(Tp, t, "left") - np.searchsorted(Tp, e_, "left")
                cols["strand"].append(k)
                cols["row"].append(i)
                cols["tss"].append(t)
                cols["endpos"].append(e_)
                cols["s"].append(s)
                cols["e"].append(e)
                cols["rank"].append(r)
                cols["X"].append((math.log1p(int(S[x])), math.log(e - s + 1), float(r), math.log1p(max(int(ends_in), 0)),
                                  math.log1p(max(int(starts_in), 0))))
                cols["pc_same"].append(bool(A.cov_bp(pcv, s, e) > 0))
                for w in WINDOWS:
                    lo, hi, cv = covw[w]
                    cols[f"cov{w}"].append(cv)
                    cols[f"link{w}"].append(int(n[lo:hi][np.abs(three[lo:hi] - e_) <= w].sum()))
                    a3, b3 = np.searchsorted(t3, e_ - w, "left"), np.searchsorted(t3, e_ + w, "right")
                    cols[f"marg{w}"].append(int(c3[b3] - c3[a3]))
    P_ = {k: np.array(v) for k, v in cols.items()}
    if "X" in P_:
        P_["X"] = P_["X"].astype(np.float64).reshape(-1, len(FEATS))
    return P_


def groups(P, c, w=100, min_cov=MIN_COV, coding=False):
    if "X" not in P:
        return []
    keep = np.ones(len(P["s"]), bool) if coding else ~P["pc_same"]
    key = P["strand"].astype(np.int64) * 10 ** 9 + P["row"]
    out = []
    for k in np.unique(key[keep]):
        g = np.nonzero((key == k) & keep)[0]
        lk, cv = P[f"link{w}"][g], P[f"cov{w}"][g]
        if (lk >= MIN_LINK).any() and (lk == 0).any() and cv.max() >= min_cov:
            out.append({"X": P["X"][g], "rank": P["rank"][g], "y": lk >= MIN_LINK, "cnt": lk, "marg": P[f"marg{w}"][g],
                        "s": int(P["s"][g[0]]), "chrom": c, "cov": int(cv.max())})
    return out


# ------------------------------------------------------------------ methods
def fit_clogit(G):
    """e1_dev.fit_clogit on the five G7 features (column indices instead of AUTH feature names)."""
    Xall = np.vstack([g["X"] for g in G])
    mu, sd = Xall.mean(0), Xall.std(0)
    sd = np.where(sd > 0, sd, 1.0)
    Xs = [(g["X"] - mu) / sd for g in G]
    Ys = [g["y"] for g in G]

    def f(wv):
        loss, grad = 0.5 * wv @ wv / C_L2, wv / C_L2
        for X, y in zip(Xs, Ys):
            s = X @ wv
            ex = np.exp(s - s.max())
            p = ex / ex.sum()
            q = ex * y
            q = q / q.sum()
            loss -= math.log(ex[y].sum()) - math.log(ex.sum())
            grad -= X.T @ (q - p)
        return loss, grad
    r = minimize(f, np.zeros(len(FEATS)), jac=True, method="L-BFGS-B")
    return {"cols": list(FEATS), "mu": mu.tolist(), "sd": sd.tolist(), "w": r.x.tolist(), "converged": bool(r.success)}


def pick_e0(g, K):
    ok = np.nonzero(g["rank"] < K)[0]
    if not len(ok):
        ok = np.arange(len(g["rank"]))
    return int(ok[np.argmax(g["rank"][ok])])


def scores(g, M):
    return {"G8": g["X"][:, 0] - 1e-6 * g["rank"], "G8T": g["marg"] - 1e-6 * g["rank"],
            "E2t": ((g["X"] - np.array(M["E2t"]["mu"])) / np.array(M["E2t"]["sd"])) @ np.array(M["E2t"]["w"])}


def picks(g, M):
    sc = scores(g, M)
    pk = {m: int(np.argmax(s)) for m, s in sc.items()}
    pk["E0"] = pick_e0(g, M["E0_K"])
    return pk, sc


def rr(g, s):
    order = np.argsort(-s, kind="stable")
    return 1.0 / (1 + int(np.nonzero(g["y"][order])[0][0]))


def evaluate(G, M, chroms):
    n = len(G)
    if not n:
        return {"n_groups": 0}
    hit = {m: [] for m in METHODS}
    mrr = {m: [] for m in ("G8", "E2t", "G8T")}
    multi, strongest_is_sup = 0, 0
    for g in G:
        pk, sc = picks(g, M)
        for m in METHODS:
            hit[m].append(bool(g["y"][pk[m]]))
        for m in mrr:
            mrr[m].append(rr(g, sc[m]))
        multi += int(g["y"].sum() >= 2)
    out = {"n_groups": n, "random": float(np.mean([g["y"].mean() for g in G])),
           "top1": {m: float(np.mean(v)) for m, v in hit.items()}, "mrr": {m: float(np.mean(v)) for m, v in mrr.items()},
           "frac_groups_with_2plus_supported_ends": multi / n,
           "cand_mean": float(np.mean([len(g["y"]) for g in G])), "supported_mean": float(np.mean([g["y"].sum() for g in G])),
           "cov_median": float(np.median([g["cov"] for g in G]))}
    bid = A.block_ids(chroms, {c: A.chrom_len(c) for c in chroms})
    B = np.zeros((len(bid), 2 + len(METHODS)))
    for i, g in enumerate(G):
        b = bid[(g["chrom"], (g["s"] - 1) // A.BLOCK)]
        B[b, 0] += 1
        B[b, 1] += g["y"].mean()
        for j, m in enumerate(METHODS):
            B[b, j + 2] += hit[m][i]
    S = A.boot_weights(len(bid)) @ B
    with np.errstate(invalid="ignore", divide="ignore"):
        acc = {"random": S[:, 1] / S[:, 0], **{m: S[:, j + 2] / S[:, 0] for j, m in enumerate(METHODS)}}
    out["ci95"] = {m: np.nanpercentile(v, [2.5, 97.5]).tolist() for m, v in acc.items()}
    pr = [("G8", "random"), ("E2t", "G8"), ("E0", "G8"), ("G8T", "G8"), ("E2t", "G8T")]
    tops = {**out["top1"], "random": out["random"]}
    out["paired"] = {f"{a}-{b}": {"diff": tops[a] - tops[b], "ci95": np.nanpercentile(acc[a] - acc[b], [2.5, 97.5]).tolist()}
                     for a, b in pr}
    return out


def strata(G, M):
    cand = {"0": 0, "1": 0, "2+": 0}
    top = {m: {"0": 0, "1": 0, "2+": 0} for m in METHODS}
    hit1 = {m: [] for m in METHODS}
    cat = lambda x: "0" if x == 0 else "1" if x == 1 else "2+"   # noqa: E731
    for g in G:
        for x in g["cnt"]:
            cand[cat(int(x))] += 1
        pk, _ = picks(g, M)
        for m in METHODS:
            top[m][cat(int(g["cnt"][pk[m]]))] += 1
            hit1[m].append(bool(g["cnt"][pk[m]] >= 1))
    n = len(G)
    return {"n_groups": n, "candidates": cand, "top_pick": {m: {k: v / n for k, v in d.items()} for m, d in top.items()} if n else {},
            "top1_if_one_molecule_counts": {m: float(np.mean(v)) for m, v in hit1.items()} if n else {}}


def verdict(ev):
    if ev["n_groups"] < MIN_TEST:
        return {"overall": "INSUFFICIENT", "reason": f"test groups {ev['n_groups']} < {MIN_TEST}"}
    a, b = ev["paired"]["G8-random"], ev["paired"]["E2t-G8"]
    Ta = bool(a["diff"] >= 0.20 and a["ci95"][0] > 0)
    Tb = bool(b["ci95"][1] < 0.05)
    if Ta and Tb:
        overall = "CONSISTENT"
    elif (b["diff"] >= 0.10 and b["ci95"][0] > 0) or a["ci95"][1] < 0.10:
        overall = "INCONSISTENT"
    elif Ta or Tb:
        overall = "PARTIAL"
    else:
        overall = "INCONCLUSIVE"
    return {"overall": overall, "Ta": Ta, "Tb": Tb, "G8-random": a, "E2t-G8": b}


# ------------------------------------------------------------------ modes
def prepare(chroms, cond):
    starts, lib = load_starts(chroms)
    fill = load_fill(COND[cond]["fill"], set(chroms))
    tif = load_tif(COND[cond]["tif"], set(chroms))
    pc = A.v41_pc(chroms)
    P = {c: build(c, starts, fill, tif, pc[c]) for c in chroms}
    return P, fill, tif, lib


def coord_check(chroms, fill, tif):
    """Distance from each TIF molecule 3' end to the nearest kept 3'T-fill site on the same strand (training only)."""
    d, w = [], []
    for c in chroms:
        for st in "+-":
            P = fill.get((c, st), (np.zeros(0, np.int64),) * 3)[0]
            five, three, n = tif.get((c, st), (np.zeros(0, np.int64),) * 3)
            if not len(P) or not len(three):
                continue
            j = np.searchsorted(P, three)
            left, right = P[np.clip(j - 1, 0, len(P) - 1)], P[np.clip(j, 0, len(P) - 1)]
            dd = np.minimum(np.abs(three - left), np.abs(three - right))
            d.append(dd)
            w.append(n)
    d, w = np.concatenate(d), np.concatenate(w)
    return {f"frac_molecules_within_{x}nt": float(w[d <= x].sum() / w.sum()) for x in (0, 2, 10, 50, 100, 1000)}


def dev():
    t0 = time.time()
    os.makedirs(f"{OUT}/dev", exist_ok=True)
    P, fill, tif, lib = prepare(TRAIN, "ctrl")
    G = {c: groups(P[c], c) for c in TRAIN}
    n = sum(len(v) for v in G.values())
    feas = {"train_groups": n, "gate_train_min": GATE_TRAIN, "gate_pass": n >= GATE_TRAIN,
            "train_groups_per_chrom": {c: len(v) for c, v in G.items()},
            "cage_lib_tags": lib,
            "coord_check": coord_check(TRAIN, fill, tif)}
    print("feasibility", json.dumps(feas), flush=True)
    if not feas["gate_pass"]:
        json.dump({"feasibility": feas}, open(f"{OUT}/dev/DEV.json", "w"), indent=1)
        print("FEASIBILITY GATE FAILED: stop")
        return
    res = {m: {c: [] for c in TRAIN} for m in ("random",) + METHODS}
    kl = {}
    for h in TRAIN:
        tr = [g for c in TRAIN if c != h for g in G[c]]
        K = max(KS, key=lambda K: (np.mean([g["y"][pick_e0(g, K)] for g in tr]), -K))
        kl[h] = K
        Mh = {"E0_K": K, "E2t": fit_clogit(tr)}
        for g in G[h]:
            pk, _ = picks(g, Mh)
            res["random"][h].append(float(g["y"].mean()))
            for m in METHODS:
                res[m][h].append(bool(g["y"][pk[m]]))
        print(h, len(G[h]), {m: round(float(np.mean(v[h])), 3) if v[h] else None for m, v in res.items()}, flush=True)
    allg = [g for c in TRAIN for g in G[c]]
    pooled = {m: float(np.mean([x for c in TRAIN for x in v[c]])) for m, v in res.items()}
    kfin = max(KS, key=lambda K: (np.mean([g["y"][pick_e0(g, K)] for g in allg]), -K))
    model = {"plan": "docs/auth/g7/PLAN_TIF.md", "E0_K": kfin, "E2t": fit_clogit(allg), "features": list(FEATS),
             "created": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    json.dump(model, open(f"{OUT}/dev/MODEL.json", "w"), indent=1)
    devres = {"feasibility": feas, "n_groups_train": len(allg), "loco_top1": pooled, "E0_K_loco": kl, "E0_K_final": kfin,
              "coef_standardised": dict(zip(FEATS, model["E2t"]["w"])), "converged": model["E2t"]["converged"],
              "group_stats": {"cand_mean": float(np.mean([len(g["y"]) for g in allg])), "supported_mean": float(np.mean([g["y"].sum() for g in allg])),
                              "frac_2plus_supported": float(np.mean([g["y"].sum() >= 2 for g in allg]))},
              "seconds": round(time.time() - t0, 1)}
    json.dump(devres, open(f"{OUT}/dev/DEV.json", "w"), indent=1, default=float)
    print(json.dumps({k: devres[k] for k in ("n_groups_train", "loco_top1", "E0_K_final", "coef_standardised", "group_stats")}, indent=1))


def check_frozen():
    assert os.path.exists(FROZEN), "outputs/AUTH_G7/FROZEN missing"
    fz = json.load(open(FROZEN))
    assert all(p in fz for p in REQUIRED), "FROZEN incomplete"
    bad = [p for p, h in fz.items() if A.sha256(f"{ROOT}/{p}") != h]
    assert not bad, f"changed since the freeze: {bad}"
    assert not os.path.exists(RESULT), "the G7 test has already been read once"
    return fz


def test():
    t0 = time.time()
    fz = check_frozen()
    with open(f"{OUT}/test_attempts.log", "a") as fh:
        fh.write(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()) + " --mode test started\n")
    M = json.load(open(f"{OUT}/dev/MODEL.json"))
    P, fill, tif, lib = prepare(TEST, "ctrl")
    G = [g for c in TEST for g in groups(P[c], c)]
    main_ev = evaluate(G, M, TEST)
    out = {"plan": "docs/auth/g7/PLAN_TIF.md", "chroms": list(TEST), "main": main_ev, "verdict": verdict(main_ev),
           "window50": evaluate([g for c in TEST for g in groups(P[c], c, 50)], M, TEST),
           "window200": evaluate([g for c in TEST for g in groups(P[c], c, 200)], M, TEST),
           "cov30": evaluate([g for c in TEST for g in groups(P[c], c, 100, 30)], M, TEST),
           "with_coding": evaluate([g for c in TEST for g in groups(P[c], c, coding=True)], M, TEST),
           "strata_0_1_2": strata(G, M),
           "per_chrom": {c: evaluate([g for g in G if g["chrom"] == c], M, [c]) for c in TEST}}
    Pi, _, _, _ = prepare(TEST, "imatinib")
    out["imatinib"] = evaluate([g for c in TEST for g in groups(Pi[c], c)], M, TEST)
    out["frozen"] = fz
    out["seconds"] = round(time.time() - t0, 1)
    json.dump(out, open(RESULT, "x"), indent=1, default=float)
    print(json.dumps({"verdict": out["verdict"], "n": main_ev["n_groups"], "random": main_ev.get("random"), "top1": main_ev.get("top1"),
                      "imatinib_top1": out["imatinib"].get("top1"), "imatinib_n": out["imatinib"]["n_groups"]}, indent=1, default=float))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", required=True, choices=["dev", "freeze", "check", "test"])
    a = ap.parse_args()
    if a.mode == "dev":
        dev()
    elif a.mode == "freeze":
        assert not os.path.exists(FROZEN)
        fz = {p: A.sha256(f"{ROOT}/{p}") for p in REQUIRED}
        json.dump(fz, open(FROZEN, "x"), indent=1)
        print(json.dumps(fz, indent=1))
    elif a.mode == "check":
        print("FROZEN ok:", len(check_frozen()))
    else:
        test()


if __name__ == "__main__":
    main()
