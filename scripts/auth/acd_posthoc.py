#!/usr/bin/env python3
"""AUTH post hoc analyses A + C + D (docs/auth/acd/PLAN_ACD.md, frozen 2026-12-04, sha256 0f396fdc...).  All three test
sets have been read before, so everything here is post hoc; frozen models only, nothing is refitted.

A  the frozen locus-level models on K562 (TIF-Seq2): the 18 AUTH features are computed for the G7 candidates with
   auth_lib.build_pairs from K562 evidence (FANTOM5 K562 CAGE in DPI peaks; 3'T-fill clusters as the 3'-end sites:
   quant_nrep = 3 for kept sites, signal = max over the two replicates of reads per million 3'T-fill reads, all clusters
   as the internal end sites) and normalised with v1_lib.normalise.  Primary: V1 - G8 on the 260 non-coding test groups.
C  depth sensitivity of the molecule labels on WTC11 (E1), H1 (E1-H1) and K562 (G7): C1 down-sampling (each read or
   molecule kept with probability 0.5 / 0.25, 20 resamples), C1b pooled replicates, C2 relative labels, C3 hard cases
   (the strongest end is linked by >= 2 molecules to another start inside the span).
D  transcript-level matching on the WTC11 E1 groups (Fig. 2c / 2d): a unit matches if a truth lnc transcript on its
   strand has its 5' end within W of the start and its 3' end within W of the end (W = 100; 250 / 500 reported).
  acd_posthoc.py --part check     -> outputs/AUTH_ACD/CHECK.json (A feature mapping, no labels)
  acd_posthoc.py --part freeze    -> outputs/AUTH_ACD/FROZEN
  acd_posthoc.py --part run       -> outputs/AUTH_ACD/RESULT.json (once)
"""
import argparse
import gzip
import json
import os
import sys
import time
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import auth_lib as A                       # noqa: E402
import e1_dev as ED                        # noqa: E402
import e1_labels as EL                     # noqa: E402
import e1h1 as H                           # noqa: E402
import g7_tif as G7                        # noqa: E402
import v1_lib as V                         # noqa: E402
import v1_check as VC                      # noqa: E402

ROOT = A.ROOT
AUTH_OUT = f"{ROOT}/outputs/AUTH"
OUT = f"{ROOT}/outputs/AUTH_ACD"
K5 = f"{OUT}/k562"
CHECK, FROZEN, RESULT = f"{OUT}/CHECK.json", f"{OUT}/FROZEN", f"{OUT}/RESULT.json"
W = 100
FRACS, NRES = (0.5, 0.25), 20
REL = ((0.10, 30), (0.05, 60))
TXW = (100, 250, 500)
SMD_MAX = 1.0
SIG = A.FI["log_quant_signal"]
ALL = tuple(A.TRAIN) + tuple(A.TEST) + tuple(A.SECONDARY)
WTC_BAMS = (EL.BAM, f"{ROOT}/data/wtc11/encode/ENCFF388HXU.bam", f"{ROOT}/data/wtc11/encode/ENCFF985LGZ.bam")
REQUIRED = ("scripts/auth/acd_posthoc.py", "scripts/auth/auth_lib.py", "scripts/auth/v1_lib.py", "scripts/auth/v1_check.py",
            "scripts/auth/g7_tif.py", "scripts/auth/e1h1.py", "scripts/auth/e1_dev.py", "scripts/auth/e1_labels.py",
            "docs/auth/acd/PLAN_ACD.md", "outputs/AUTH_ACD/CHECK.json", "outputs/AUTH_V1/dev/MODEL_V1.json",
            "outputs/AUTH/dev/MODEL.json", "outputs/AUTH_E1/dev/MODEL_E1.json", "outputs/AUTH_E1H1/dev/MODEL.json",
            "outputs/AUTH_G7/dev/MODEL.json")

A.open_test()
LEN = {}


def lengths():
    A.OUT = AUTH_OUT
    for c in ALL:
        LEN[c] = A.chrom_len(c)


_W = {}


def bweights(chroms):
    key = tuple(chroms)
    if key not in _W:
        bid = A.block_ids(chroms, {c: LEN[c] for c in chroms})
        _W[key] = (bid, A.boot_weights(len(bid)))
    return _W[key]


# ------------------------------------------------------------------ A: K562 18-feature pairs
def fill_clusters(paths, chroms):
    """g7_tif.load_fill keeping every cluster: {(c, st): [(site, kept, reads per replicate)]}; reads per replicate (all contigs)."""
    per = defaultdict(lambda: defaultdict(lambda: np.zeros(len(paths), np.int64)))
    tot = np.zeros(len(paths), np.int64)
    for k, p in enumerate(paths):
        with gzip.open(p, "rt") as fh:
            for line in fh:
                f = line.split("\t")
                if len(f) < 4 or f[0].startswith(("track", "browser", "#")):
                    continue
                v = float(f[3])
                if v == 0:
                    continue
                r = int(round(abs(v)))
                tot[k] += r * (int(f[2]) - int(f[1]))
                if f[0] not in chroms:
                    continue
                st = "+" if v > 0 else "-"
                for x in range(int(f[1]) + 1, int(f[2]) + 1):
                    per[(f[0], st)][x][k] += r
    out = {}
    for key, d in per.items():
        pos = np.array(sorted(d), np.int64)
        M = np.array([d[x] for x in pos], np.int64).reshape(-1, len(paths))
        rows, i = [], 0
        while i < len(pos):
            j = i
            while j + 1 < len(pos) and pos[j + 1] - pos[i] <= G7.CLUST:
                j += 1
            pooled = M[i:j + 1].sum(1)
            site = int(pos[i + int(np.argmax(pooled))])
            t = M[i:j + 1].sum(0)
            rows.append((site, bool((t > 0).all() and t.sum() >= G7.FILL_MIN), t))
            i = j + 1
        out[key] = rows
    return out, tot


def k562_pairs(chroms, P7, fill7):
    """auth_lib pairs for K562 (cached in outputs/AUTH_ACD/k562/pairs), raw and v1-normalised X, aligned to the G7
    candidates: returns {c: (Xraw, Xnorm)} with rows in the order of the G7 pairs P7[c]."""
    A.OUT = K5
    os.makedirs(f"{K5}/evidence", exist_ok=True)
    if not os.path.exists(f"{K5}/seq"):
        os.symlink(f"{AUTH_OUT}/seq", f"{K5}/seq")
    need = [c for c in chroms if not os.path.exists(f"{K5}/evidence/{c}.json")]
    if need:
        ctss, _ = V.load_ctss(G7.CAGE, need)
        peaks = V.load_dpi(need)
        rows, tot = fill_clusters(G7.COND["ctrl"]["fill"], set(need))
        for c in need:
            quant, signal = [], []
            for st in "+-":
                rr = rows.get((c, st), [])
                kept = np.array([r[0] for r in rr if r[1]], np.int64)
                assert np.array_equal(kept, fill7[(c, st)][0]), (c, st, "kept sites differ from g7_tif.load_fill")
                assert np.array_equal(np.array([r[2].sum() for r in rr if r[1]], np.int64), fill7[(c, st)][1]), (c, st)
                assert np.array_equal(np.sort(np.array([r[0] for r in rr], np.int64)), fill7[(c, st)][2]), (c, st)
                for site, ok, t in rr:
                    quant.append({"pos": site, "strand": st, "frac": 1.0 if ok else 0.0})
                    if ok:
                        signal.append([site, st, float(max(t[k] * 1e6 / tot[k] for k in range(len(tot))))])
            quant.sort(key=lambda q: (q["pos"], q["strand"]))
            ev = {"cage": VC.dpi_clusters(ctss[c], peaks[c]), "quant": quant, "signal": signal,
                  "fill_reads_per_replicate": tot.tolist()}
            json.dump(ev, open(f"{K5}/evidence/{c}.json.tmp", "w"))
            os.replace(f"{K5}/evidence/{c}.json.tmp", f"{K5}/evidence/{c}.json")
    _, lib = V.load_ctss(G7.CAGE, chroms[:1])
    pc = A.v41_pc(chroms)
    out = {}
    for c in chroms:
        P = A.build_pairs(c, pc[c], truth={"ts": []}, obs=[("+", 1, 1)])
        Xn = V.normalise(P, float(sum(lib)), len(lib))
        idx = {(int(k), int(t), int(e)): i for i, (k, t, e) in enumerate(zip(P["strand"], P["tss"], P["endpos"]))}
        p7 = P7[c]
        if "X" not in p7:
            out[c] = (np.zeros((0, len(A.FEATURES))), np.zeros((0, len(A.FEATURES))))
            continue
        m = np.array([idx[(int(k), int(t), int(e))] for k, t, e in zip(p7["strand"], p7["tss"], p7["endpos"])], np.int64)
        assert len(m) == len(set(m.tolist())), c
        assert np.array_equal(P["rank"][m], p7["rank"]) and np.array_equal(P["s"][m], p7["s"]) and np.array_equal(P["e"][m], p7["e"]), c
        out[c] = (P["X"][m], Xn[m])
    return out, lib


def smd_check():
    """Label-free mapping check on the training chromosomes: standardised mean differences of the 18 features."""
    t0 = time.time()
    v1m = json.load(open(f"{V.OUTV}/dev/MODEL_V1.json"))
    mu, sd = np.array(v1m["true_vs_wrong"]["mu"]), np.array(v1m["true_vs_wrong"]["sd"])
    P7, fill, tif, _ = G7.prepare(A.TRAIN, "ctrl")
    K, lib = k562_pairs(A.TRAIN, P7, fill)
    Xk = np.vstack([K[c][1] for c in A.TRAIN])
    pc = A.v41_pc(A.TRAIN)
    libw = v1m["normalisation_constants"]["cage_tags_per_sample"]
    Xw = np.vstack([V.load_pairs("wtc11", c, pc, libw)["X"] for c in A.TRAIN])
    libh = V.check_values()["h1"]["cage_lib_tags"]
    Xh = np.vstack([V.load_pairs("h1", c, pc, libh)["X"] for c in A.TRAIN])
    smd = (Xk.mean(0) - Xw.mean(0)) / sd
    res = {"doc": "K562 vs WTC11-DPI all candidate pairs on the training chromosomes, in units of the v1 model sd",
           "n_pairs": {"k562": len(Xk), "wtc11_dpi": len(Xw), "h1": len(Xh)}, "k562_cage_lib": [int(x) for x in lib],
           "features": {f: {"k562_mean": float(Xk[:, i].mean()), "wtc11_dpi_mean": float(Xw[:, i].mean()), "h1_mean": float(Xh[:, i].mean()),
                            "model_mu": float(mu[i]), "model_sd": float(sd[i]), "smd_k562_vs_wtc11dpi": float(smd[i]),
                            "smd_k562_vs_model_mu": float((Xk[:, i].mean() - mu[i]) / sd[i]),
                            "smd_h1_vs_wtc11dpi": float((Xh[:, i].mean() - Xw[:, i].mean()) / sd[i])}
                        for i, f in enumerate(A.FEATURES)},
           "triggered": [f for i, f in enumerate(A.FEATURES) if abs(smd[i]) > SMD_MAX], "smd_max": SMD_MAX,
           "seconds": round(time.time() - t0, 1)}
    json.dump(res, open(CHECK, "w"), indent=1)
    print(json.dumps({"triggered": res["triggered"], "smd": {f: round(v["smd_k562_vs_wtc11dpi"], 2) for f, v in res["features"].items()}}, indent=1))


# ------------------------------------------------------------------ generic labels, groups and summaries
def start_index(T, reads):
    """Per start (strand, row) with kept candidates: candidate indices, reads near the start and the reads x candidates
    incidence (3' end within W of the end).  T: candidate table; reads: {strand: (five sorted, three[, n])}."""
    key = T["strand"].astype(np.int64) * 10 ** 9 + T["row"]
    out = []
    for k in np.unique(key[T["keep"]]):
        g = np.nonzero((key == k) & T["keep"])[0]
        st = A.STR[int(T["strand"][g[0]])]
        t = int(T["tss"][g[0]])
        rd = reads.get(st)
        if rd is None or not len(rd[0]):
            continue
        lo, hi = np.searchsorted(rd[0], t - W, "left"), np.searchsorted(rd[0], t + W, "right")
        cov = int(rd[2][lo:hi].sum())
        if cov < G7.MIN_COV:
            continue
        inc = np.abs(rd[1][lo:hi][:, None] - T["endpos"][g][None, :]) <= W
        out.append({"g": g, "st": st, "lo": lo, "hi": hi, "inc": inc})
    return out


def labels_from(S, wts):
    """[(g, link, cov)] for given read weights {strand: array}."""
    res = []
    for x in S:
        w_ = wts[x["st"]][x["lo"]:x["hi"]]
        res.append((x["g"], w_ @ x["inc"], int(w_.sum())))
    return res


def make_groups(T, lab, chrom, rule=("abs",)):
    G = []
    for g, link, cov in lab:
        if rule[0] == "abs":
            sup, comp = link >= 2, link == 0
            ok = cov >= G7.MIN_COV
        else:
            sup = (link >= 2) & (link >= rule[1] * cov)
            comp = (link == 0) & (cov >= rule[2])
            ok = True
        if ok and sup.any() and comp.any():
            G.append({"g": g, "y": sup, "cnt": link, "cov": cov, "chrom": chrom, "s": int(T["s"][g[0]])})
    return G


def hits(G, D, methods):
    """D: {chrom: candidate table}; each group's top-ranked candidate per method."""
    return {m: [bool(x["y"][int(np.argmax(D[x["chrom"]]["score"][m][x["g"]]))]) for x in G] for m in methods}


def point(G, D, methods):
    if not G:
        return {"n_groups": 0}
    h = hits(G, D, methods)
    return {"n_groups": len(G), "random": float(np.mean([x["y"].mean() for x in G])), "top1": {m: float(np.mean(v)) for m, v in h.items()}}


def summarise(G, D, methods, pairs, chroms):
    out = point(G, D, methods)
    if not G:
        return out
    h = hits(G, D, methods)
    bid, Wb = bweights(chroms)
    B = np.zeros((len(bid), 2 + len(methods)))
    for i, x in enumerate(G):
        b = bid[(x["chrom"], (x["s"] - 1) // A.BLOCK)]
        B[b, 0] += 1
        B[b, 1] += x["y"].mean()
        for j, m in enumerate(methods):
            B[b, j + 2] += h[m][i]
    S = Wb @ B
    with np.errstate(invalid="ignore", divide="ignore"):
        acc = {"random": S[:, 1] / S[:, 0], **{m: S[:, j + 2] / S[:, 0] for j, m in enumerate(methods)}}
    tops = {**out["top1"], "random": out["random"]}
    out["ci95"] = {m: np.nanpercentile(v, [2.5, 97.5]).tolist() for m, v in acc.items()}
    out["paired"] = {f"{a}-{b}": {"diff": tops[a] - tops[b], "ci95": np.nanpercentile(acc[a] - acc[b], [2.5, 97.5]).tolist()} for a, b in pairs}
    return out


def diffs(p, keys):
    tops = {**p.get("top1", {}), "random": p.get("random")}
    return {f"{a}-{b}": (tops[a] - tops[b]) if p.get("n_groups") else None for a, b in keys}


# ------------------------------------------------------------------ datasets
def table(P, X, keep, score):
    return {"strand": P["strand"], "row": P["row"], "tss": P["tss"], "endpos": P["endpos"], "s": P["s"], "e": P["e"],
            "rank": P["rank"], "X": X, "keep": keep, "score": score}


def wtc11():
    A.OUT = AUTH_OUT
    ME = json.load(open(f"{EL.OUT}/dev/MODEL_E1.json"))
    auth = json.load(open(f"{AUTH_OUT}/dev/MODEL.json"))["true_vs_wrong"]
    D = {}
    for c in A.TEST:
        z = dict(np.load(f"{AUTH_OUT}/pairs/{c}.npz"))
        X = z["X"]
        sc = {"G8": X[:, SIG] - 1e-6 * z["rank"], "E2": ED.score_clogit(ME["E2"], {"X": X}), "E4": ED.score_clogit(ME["E4"], {"X": X}),
              "E3": A.logit(auth, X)}
        D[c] = table(z, X, X[:, A.FI["pc_same"]] == 0, sc)
    starts = {c: {st: A.evidence(c)[0]["tss"][st][:, 0] for st in A.STR} for c in A.TEST}
    return D, starts


def h1():
    MH = json.load(open(f"{H.OUT}/dev/MODEL.json"))
    v1m = json.load(open(f"{V.OUTV}/dev/MODEL_V1.json"))["true_vs_wrong"]
    P = H.load_all(V.H1_TEST)
    D = {}
    for c in V.H1_TEST:
        X = P[c]["X"]
        sc = {"G8": X[:, SIG] - 1e-6 * P[c]["rank"], "E2": ED.score_clogit(MH["E2"], {"X": X}), "E4": ED.score_clogit(MH["E4"], {"X": X}),
              "E3": A.logit(v1m, X)}
        D[c] = table(P[c], X, X[:, A.FI["pc_same"]] == 0, sc)
    V.use("h1")
    starts = {c: {st: A.evidence(c)[0]["tss"][st][:, 0] for st in A.STR} for c in V.H1_TEST}
    return D, starts


def k562(chroms, coding=False, P7=None, fill=None):
    MG = json.load(open(f"{G7.OUT}/dev/MODEL.json"))
    v1m = json.load(open(f"{V.OUTV}/dev/MODEL_V1.json"))["true_vs_wrong"]
    auth = json.load(open(f"{AUTH_OUT}/dev/MODEL.json"))["true_vs_wrong"]
    chk = json.load(open(CHECK))
    if P7 is None:
        P7, fill, _, _ = G7.prepare(chroms, "ctrl")
    K, _ = k562_pairs(chroms, P7, fill)
    D = {}
    for c in chroms:
        p = P7[c]
        if "X" not in p:
            continue
        Xraw, Xn = K[c]
        Xv = Xn.copy()
        for f in chk["triggered"]:
            Xv[:, A.FI[f]] = v1m["mu"][A.FI[f]]
        e2 = MG["E2t"]
        sc = {"G8": p["X"][:, 0] - 1e-6 * p["rank"], "G8T": p["marg100"] - 1e-6 * p["rank"],
              "E2t": ((p["X"] - np.array(e2["mu"])) / np.array(e2["sd"])) @ np.array(e2["w"]),
              "V1": A.logit(v1m, Xn), "AUTH": A.logit(auth, Xraw), "V1map": A.logit(v1m, Xv)}
        T = table(p, Xn, np.ones(len(p["s"]), bool) if coding else ~p["pc_same"].astype(bool), sc)
        for w in G7.WINDOWS:
            T[f"link{w}"], T[f"cov{w}"] = p[f"link{w}"], p[f"cov{w}"]
        D[c] = T
    A.OUT = K5
    starts = {c: {st: A.evidence(c)[0]["tss"][st][:, 0] for st in A.STR} for c in chroms}
    return D, starts, P7, fill


def g7_groups(D, chroms, w=100, min_cov=G7.MIN_COV):
    """G7 groups from the stored G7 labels (link<w>, cov<w>)."""
    G = []
    for c in chroms:
        if c not in D:
            continue
        T = D[c]
        key = T["strand"].astype(np.int64) * 10 ** 9 + T["row"]
        for k in np.unique(key[T["keep"]]):
            g = np.nonzero((key == k) & T["keep"])[0]
            lk, cv = T[f"link{w}"][g], T[f"cov{w}"][g]
            if (lk >= 2).any() and (lk == 0).any() and cv.max() >= min_cov:
                G.append({"g": g, "y": lk >= 2, "cnt": lk, "cov": int(cv.max()), "chrom": c, "s": int(T["s"][g[0]])})
    return G


# ------------------------------------------------------------------ C
def hard_cases(G, T_by_c, starts, reads_by_c):
    """C3 flag per group: the G8 end is linked by >= 2 molecules to another start inside the span (> 200 nt from this start)."""
    flags = []
    for x in G:
        T = T_by_c[x["chrom"]]
        j = x["g"][int(np.argmax(T["score"]["G8"][x["g"]]))]
        st, t, e = A.STR[int(T["strand"][j])], int(T["tss"][j]), int(T["endpos"][j])
        U = starts[x["chrom"]][st]
        U = U[(U > min(t, e)) & (U < max(t, e)) & (np.abs(U - t) > 200)]
        rd = reads_by_c[x["chrom"]].get(st)
        best = 0
        for u in U:
            lo, hi = np.searchsorted(rd[0], u - W, "left"), np.searchsorted(rd[0], u + W, "right")
            m = np.abs(rd[1][lo:hi] - e) <= W
            best = max(best, int(rd[2][lo:hi][m].sum()))
        flags.append(best >= 2)
    return flags


def depth(name, D, chroms, reads, weighted, methods, pairs, keys, starts, pooled=None, expect=None):
    """C1, C1b, C2, C3 for one dataset.  reads: {c: {strand: arrays}}; pooled: same for pooled replicates (or None)."""
    t0 = time.time()
    S = {c: start_index(D[c], reads[c]) for c in chroms}
    full = {c: labels_from(S[c], {st: reads[c][st][2] for st in reads[c]}) for c in chroms}
    G = [x for c in chroms for x in make_groups(D[c], full[c], c)]
    res = {"full": summarise(G, D, methods, pairs, chroms)}
    if expect:
        assert res["full"]["n_groups"] == expect["n"], (name, res["full"]["n_groups"], expect["n"])
        for m, v in expect["top1"].items():
            assert abs(res["full"]["top1"][m] - v) < 1e-9, (name, m, res["full"]["top1"][m], v)
    print(name, "full reproduced", res["full"]["n_groups"], {m: round(v, 3) for m, v in res["full"]["top1"].items()}, flush=True)
    # C1 down-sampling
    res["C1"] = {}
    for f in FRACS:
        runs = []
        for seed in range(1, NRES + 1):
            rng = np.random.default_rng([seed, int(round(f * 1000))])
            lab = {}
            for c in chroms:
                wts = {}
                for st in A.STR:
                    if st not in reads[c]:
                        continue
                    n = len(reads[c][st][0])
                    wts[st] = rng.binomial(reads[c][st][2], f) if weighted else (rng.random(n) < f).astype(np.int64)
                lab[c] = labels_from(S[c], wts)
            Gs = [x for c in chroms for x in make_groups(D[c], lab[c], c)]
            p = point(Gs, D, methods)
            runs.append({"n_groups": p["n_groups"], "random": p.get("random"), "top1": p.get("top1"), "diff": diffs(p, keys)})
        agg = {"n_groups_mean": float(np.mean([r["n_groups"] for r in runs]))}
        for k in keys:
            ka = f"{k[0]}-{k[1]}"
            v = np.array([r["diff"][ka] for r in runs if r["diff"][ka] is not None])
            agg[ka] = {"mean": float(v.mean()), "p2_5": float(np.percentile(v, 2.5)), "p97_5": float(np.percentile(v, 97.5)),
                       "full": res["full"]["paired"][ka]["diff"] if ka in res["full"]["paired"] else None}
        agg["top1_mean"] = {m: float(np.mean([r["top1"][m] for r in runs])) for m in methods}
        agg["random_mean"] = float(np.mean([r["random"] for r in runs]))
        res["C1"][str(f)] = {"summary": agg, "runs": runs}
        print(name, "C1", f, json.dumps({k: (round(v["mean"], 3) if isinstance(v, dict) else v) for k, v in agg.items() if k != "top1_mean"}), flush=True)
    # C1b pooled replicates
    if pooled is not None:
        Sp = {c: start_index(D[c], pooled[c]) for c in chroms}
        labp = {c: labels_from(Sp[c], {st: pooled[c][st][2] for st in pooled[c]}) for c in chroms}
        Gp = [x for c in chroms for x in make_groups(D[c], labp[c], c)]
        res["C1b_pooled"] = summarise(Gp, D, methods, pairs, chroms)
        res["C1b_pooled"]["reads"] = {st: int(sum(len(pooled[c][st][0]) for c in chroms)) for st in A.STR}
        res["C1b_pooled"]["reads_main"] = {st: int(sum(len(reads[c][st][0]) for c in chroms)) for st in A.STR}
    # C2 relative labels
    res["C2"] = {}
    for fr, cm in REL:
        Gr = [x for c in chroms for x in make_groups(D[c], full[c], c, ("rel", fr, cm))]
        res["C2"][f"frac{fr}_cov{cm}"] = summarise(Gr, D, methods, pairs, chroms)
    # C3 hard cases
    fl = []
    for c in chroms:
        Gc = [x for x in G if x["chrom"] == c]
        fl += hard_cases(Gc, D, starts, reads)
    Gc_order = [x for c in chroms for x in G if x["chrom"] == c]
    hh = hits(Gc_order, D, ["G8"])["G8"]
    hard = [x for x, f_ in zip(Gc_order, fl) if f_]
    rest = [x for x, f_ in zip(Gc_order, fl) if not f_]
    res["C3"] = {"n_groups": len(Gc_order), "n_hard": len(hard), "G8_misses": int(sum(not h for h in hh)),
                 "G8_misses_hard": int(sum((not h) and f_ for h, f_ in zip(hh, fl))),
                 "hard": summarise(hard, D, methods, pairs, chroms), "rest": point(rest, D, methods)}
    res["seconds"] = round(time.time() - t0, 1)
    print(name, "C2", {k: (v["n_groups"], {a: round(b["diff"], 3) for a, b in v.get("paired", {}).items()}) for k, v in res["C2"].items()}, flush=True)
    print(name, "C3", {k: res["C3"][k] for k in ("n_groups", "n_hard", "G8_misses", "G8_misses_hard")}, flush=True)
    return res


# ------------------------------------------------------------------ D
def tx_ends(c, truth_dir):
    d = json.load(open(f"{truth_dir}/truth/{c}.json"))
    out = {"+": [], "-": []}
    for L in d["loci"]:
        if L["k"] != "l":
            continue
        for t in L["tx"]:
            s, e = t["exons"][0][0], t["exons"][-1][1]
            out[L["strand"]].append((s, e) if L["strand"] == "+" else (e, s))     # (5' end, 3' end)
    spans = sorted((L["strand"], L["start"], L["end"]) for L in d["loci"] if L["k"] == "l")
    return {st: np.array(v, np.int64).reshape(-1, 2) for st, v in out.items()}, spans


def transcript_level(G, D, chroms, truth_dir, methods, ref):
    """Fig. 2c / 2d at transcript level (and the S50 version for comparison)."""
    TX, SP = {}, {}
    for c in chroms:
        TX[c], SP[c] = tx_ends(c, truth_dir)
    flags = {"s50": []}
    for w in TXW:
        flags[f"tx{w}"] = []
    for x in G:
        T = D[x["chrom"]]
        st = A.STR[int(T["strand"][x["g"][0]])]
        t = T["tss"][x["g"]]
        e = T["endpos"][x["g"]]
        tx = TX[x["chrom"]][st]
        for w in TXW:
            if len(tx):
                m = (np.abs(t[:, None] - tx[None, :, 0]) <= w) & (np.abs(e[:, None] - tx[None, :, 1]) <= w)
                flags[f"tx{w}"].append(m.any(1))
            else:
                flags[f"tx{w}"].append(np.zeros(len(t), bool))
        s50 = np.zeros(len(t), bool)
        ss, ee = T["s"][x["g"]], T["e"][x["g"]]
        for j in range(len(t)):
            for st2, gs, ge in SP[x["chrom"]]:
                if st2 != st:
                    continue
                ov = min(int(ee[j]), ge) - max(int(ss[j]), gs) + 1
                if ov > 0 and ov / (ge - gs + 1) >= 0.5 and ov / (int(ee[j]) - int(ss[j]) + 1) >= 0.5:
                    s50[j] = True
                    break
        flags["s50"].append(s50)
    bid, Wb = bweights(chroms)
    out = {}
    for name, F in flags.items():
        tab = {"match_and_supported": 0, "match_not_supported": 0, "supported_not_match": 0, "neither": 0}
        rows = np.zeros((len(bid), 1 + 2 * len(methods)))
        pt = defaultdict(float)
        for x, f in zip(G, F):
            y = x["y"]
            tab["match_and_supported"] += int((f & y).sum())
            tab["match_not_supported"] += int((f & ~y).sum())
            tab["supported_not_match"] += int((~f & y).sum())
            tab["neither"] += int((~f & ~y).sum())
            b = bid[(x["chrom"], (x["s"] - 1) // A.BLOCK)]
            rows[b, 0] += 1
            T = D[x["chrom"]]
            for j, m in enumerate(methods):
                k = int(np.argmax(T["score"][m][x["g"]]))
                rows[b, 1 + 2 * j] += f[k]
                rows[b, 2 + 2 * j] += y[k]
                pt[f"{m}_match"] += f[k]
                pt[f"{m}_supported"] += y[k]
        n = len(G)
        S = Wb @ rows
        with np.errstate(invalid="ignore", divide="ignore"):
            rate = {m: S[:, 1 + 2 * j] / S[:, 0] for j, m in enumerate(methods)}
        res = {"candidates": tab, "n_groups": n, "match_rate": {m: pt[f"{m}_match"] / n for m in methods},
               "supported_rate": {m: pt[f"{m}_supported"] / n for m in methods},
               "paired_match": {f"{m}-{ref}": {"diff": (pt[f"{m}_match"] - pt[f"{ref}_match"]) / n,
                                               "ci95": np.nanpercentile(rate[m] - rate[ref], [2.5, 97.5]).tolist()}
                                for m in methods if m != ref},
               "frac_match_supported": tab["match_and_supported"] / max(tab["match_and_supported"] + tab["match_not_supported"], 1),
               "frac_supported_matched": tab["match_and_supported"] / max(tab["match_and_supported"] + tab["supported_not_match"], 1)}
        out[name] = res
    return out


# ------------------------------------------------------------------ verdicts (plan A.5, C.3, D.3)
def verdict_A(p):
    d = p["paired"]["V1-G8"]
    lo, hi = d["ci95"]
    if hi < 0:
        v = "DEFICIT_REPLICATES"
    elif lo > 0:
        v = "BETTER"
    elif lo > -0.05:
        v = "NOT_WORSE"
    else:
        v = "INCONCLUSIVE"
    return {"verdict": v, "V1-G8": d}


def verdict_C(res, learn, locus):
    f = res["C1"]["0.5"]["summary"]
    out = {}
    for k in (f"{learn}-G8", f"{locus}-G8"):
        full, mean = f[k]["full"], f[k]["mean"]
        same_sign = (np.sign(round(full, 9)) == np.sign(round(mean, 9))) or round(full, 9) == 0 or round(mean, 9) == 0
        out[k] = {"full": full, "half_depth_mean": mean, "change": mean - full, "robust": bool(abs(mean - full) <= 0.05 and same_sign)}
    out["C1_robust"] = all(v["robust"] for v in out.values())
    r = res["C2"]["frac0.1_cov30"]
    if r.get("n_groups"):
        full_locus = res["full"]["paired"][f"{locus}-G8"]
        out["C2"] = {f"{locus}-G8": r["paired"][f"{locus}-G8"], f"{learn}-G8": r["paired"][f"{learn}-G8"],
                     "locus_still_below": (r["paired"][f"{locus}-G8"]["ci95"][1] < 0) if full_locus["ci95"][1] < 0 else None,
                     "learn_change": r["paired"][f"{learn}-G8"]["diff"] - res["full"]["paired"][f"{learn}-G8"]["diff"]}
        out["C2"]["learn_within_0.05"] = bool(abs(out["C2"]["learn_change"]) <= 0.05)
    if "C1b_pooled" in res:
        p = res["C1b_pooled"]["paired"]
        out["C1b"] = {"locus_ci_high_below_0": bool(p[f"{locus}-G8"]["ci95"][1] < 0), "learn_ci_high_below_0.05": bool(p[f"{learn}-G8"]["ci95"][1] < 0.05)}
    return out


def verdict_D(d):
    x = d["tx100"]["paired_match"]["E3-E2"]
    if x["ci95"][1] < 0.05:
        v = "ADVANTAGE_GONE"
    elif x["diff"] >= 0.05 and x["ci95"][0] > 0:
        v = "DIVERGENCE_PERSISTS"
    else:
        v = "INCONCLUSIVE"
    return {"verdict": v, "E3-E2_tx100": x, "E3-E2_s50": d["s50"]["paired_match"]["E3-E2"]}


# ------------------------------------------------------------------ run
def check_frozen():
    assert os.path.exists(FROZEN), "outputs/AUTH_ACD/FROZEN missing"
    fz = json.load(open(FROZEN))
    assert all(p in fz for p in REQUIRED), "FROZEN incomplete"
    bad = [p for p, h in fz.items() if A.sha256(f"{ROOT}/{p}") != h]
    assert not bad, f"changed since the freeze: {bad}"
    assert not os.path.exists(RESULT), "already run once"
    return fz


def run():
    t0 = time.time()
    fz = check_frozen()
    with open(f"{OUT}/run_attempts.log", "a") as fh:
        fh.write(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()) + " --part run started\n")
    lengths()
    out = {"plan": "docs/auth/acd/PLAN_ACD.md", "frozen": fz, "check": json.load(open(CHECK))}
    g7res = json.load(open(G7.RESULT))
    e1res = json.load(open(f"{EL.OUT}/RESULT_E1.json"))
    h1res = json.load(open(H.RESULT))

    # ---------------- A (and the K562 tables for C)
    KT = V.H1_TEST
    Dk, startsk, P7, fill = k562(KT)
    Gk = g7_groups(Dk, KT)
    mk = ("G8", "E2t", "V1", "AUTH", "V1map", "G8T")
    prk = [("V1", "G8"), ("V1", "E2t"), ("AUTH", "G8"), ("E2t", "G8"), ("G8", "random"), ("V1map", "G8")]
    a_main = summarise(Gk, Dk, mk, prk, KT)
    assert a_main["n_groups"] == g7res["main"]["n_groups"]
    for m in ("G8", "E2t", "G8T"):
        assert abs(a_main["top1"][m] - g7res["main"]["top1"][m]) < 1e-9, m
    A_ = {"main": a_main, "verdict": verdict_A(a_main),
          "window50": summarise(g7_groups(Dk, KT, 50), Dk, mk, prk, KT),
          "window200": summarise(g7_groups(Dk, KT, 200), Dk, mk, prk, KT),
          "cov30": summarise(g7_groups(Dk, KT, 100, 30), Dk, mk, prk, KT)}
    Dkc, _, _, _ = k562(KT, coding=True, P7=P7, fill=fill)
    A_["coding_included"] = summarise(g7_groups(Dkc, KT), Dkc, mk, prk, KT)
    assert A_["coding_included"]["n_groups"] == g7res["with_coding"]["n_groups"], A_["coding_included"]["n_groups"]
    Dtr, _, _, _ = k562(A.TRAIN)
    Gall = g7_groups(Dtr, A.TRAIN) + Gk
    Dall = {**Dtr, **Dk}
    A_["all_chromosomes"] = summarise(Gall, Dall, ("G8", "V1", "AUTH", "V1map"), [("V1", "G8"), ("AUTH", "G8"), ("G8", "random")],
                                      tuple(A.TRAIN) + tuple(KT))
    out["A"] = A_
    print("A", json.dumps(A_["verdict"], default=float), flush=True)
    print("A top1", {m: round(v, 3) for m, v in a_main["top1"].items()}, flush=True)
    json.dump(out, open(f"{OUT}/partial_A.json", "w"), indent=1, default=float)

    # ---------------- C: K562
    tif = G7.load_tif(G7.COND["ctrl"]["tif"], set(KT))
    rk = {c: {st: tif[(c, st)] for st in A.STR if (c, st) in tif} for c in KT}
    keysk = [("G8", "random"), ("E2t", "G8"), ("V1", "G8")]
    C = {"K562": depth("K562", Dk, KT, rk, True, ("G8", "E2t", "V1"), keysk, keysk, startsk,
                       expect={"n": g7res["main"]["n_groups"], "top1": {m: g7res["main"]["top1"][m] for m in ("G8", "E2t")}})}
    C["K562"]["verdict"] = verdict_C(C["K562"], "E2t", "V1")
    # ---------------- C + D: WTC11
    Dw, startsw = wtc11()
    rw = {c: EL.read_ends(c) for c in A.TEST}
    rw = {c: {st: (v[0], v[1], np.ones(len(v[0]), np.int64)) for st, v in rw[c].items()} for c in A.TEST}
    pw = {c: H.read_ends(WTC_BAMS, c) for c in A.TEST}
    pw = {c: {st: (v[0], v[1], np.ones(len(v[0]), np.int64)) for st, v in pw[c].items()} for c in A.TEST}
    keysw = [("G8", "random"), ("E4", "G8"), ("E3", "G8"), ("E2", "G8")]
    C["WTC11"] = depth("WTC11", Dw, A.TEST, rw, False, ("G8", "E2", "E4", "E3"), keysw, keysw, startsw, pooled=pw,
                       expect={"n": e1res["main"]["n_groups"], "top1": {m: e1res["main"]["top1"][m] for m in ("E2", "E3", "E4")}})
    C["WTC11"]["verdict"] = verdict_C(C["WTC11"], "E4", "E3")
    # D on WTC11 (full-depth rep1 labels = the E1 groups)
    A.OUT = AUTH_OUT
    Sw = {c: start_index(Dw[c], rw[c]) for c in A.TEST}
    Gw = [x for c in A.TEST for x in make_groups(Dw[c], labels_from(Sw[c], {st: rw[c][st][2] for st in rw[c]}), c)]
    Dd = transcript_level(Gw, Dw, A.TEST, AUTH_OUT, ("E3", "E2", "E4", "G8"), "E2")
    assert Dd["s50"]["candidates"]["match_and_supported"] == 441 and Dd["s50"]["candidates"]["match_and_supported"] + Dd["s50"]["candidates"]["match_not_supported"] == 1723, Dd["s50"]["candidates"]
    out["D"] = {"WTC11": Dd, "verdict": verdict_D(Dd)}
    print("D", json.dumps(out["D"]["verdict"], default=float), flush=True)
    # ---------------- C + D: H1
    Dh, startsh = h1()
    rh = {c: H.read_ends(H.BAMS_MAIN, c) for c in V.H1_TEST}
    rh = {c: {st: (v[0], v[1], np.ones(len(v[0]), np.int64)) for st, v in rh[c].items()} for c in V.H1_TEST}
    ph = {c: H.read_ends(H.BAMS_MAIN + (H.BAM_REP2,), c) for c in V.H1_TEST}
    ph = {c: {st: (v[0], v[1], np.ones(len(v[0]), np.int64)) for st, v in ph[c].items()} for c in V.H1_TEST}
    keysh = [("G8", "random"), ("E4", "G8"), ("E3", "G8")]
    C["H1"] = depth("H1", Dh, V.H1_TEST, rh, False, ("G8", "E2", "E4", "E3"), keysh, keysh, startsh, pooled=ph,
                    expect={"n": h1res["main"]["n_groups"], "top1": {m: h1res["main"]["top1"][m] for m in ("G8", "E2", "E3", "E4")}})
    C["H1"]["verdict"] = verdict_C(C["H1"], "E4", "E3")
    Sh = {c: start_index(Dh[c], rh[c]) for c in V.H1_TEST}
    Gh = [x for c in V.H1_TEST for x in make_groups(Dh[c], labels_from(Sh[c], {st: rh[c][st][2] for st in rh[c]}), c)]
    out["D"]["H1"] = transcript_level(Gh, Dh, V.H1_TEST, f"{V.OUTV}/h1", ("E3", "E2", "E4", "G8"), "E2")
    out["C"] = C
    out["seconds"] = round(time.time() - t0, 1)
    json.dump(out, open(RESULT, "x"), indent=1, default=float)
    print(json.dumps({"A": out["A"]["verdict"], "C": {k: v["verdict"] for k, v in C.items()}, "D": out["D"]["verdict"]}, indent=1, default=float))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", required=True, choices=["check", "freeze", "run"])
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    if a.part == "check":
        lengths()
        smd_check()
    elif a.part == "freeze":
        assert not os.path.exists(FROZEN)
        fz = {p: A.sha256(f"{ROOT}/{p}") for p in REQUIRED}
        json.dump(fz, open(FROZEN, "x"), indent=1)
        print(json.dumps(fz, indent=1))
    else:
        run()


if __name__ == "__main__":
    main()
