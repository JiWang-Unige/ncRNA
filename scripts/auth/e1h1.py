#!/usr/bin/env python3
"""AUTH-E1-H1 (docs/auth/e1/PLAN_E1_H1.md, 2026-12-03): does the E1 endpoint-pairing result replicate on H1?

Candidates / features: the v1 H1 cache (outputs/AUTH_V1/h1/pairs, FANTOM5 DPI starts, LRGASP H1 QuantSeq ends), features
normalised as in the v1 test (v1_lib.normalise).  Molecule labels: H1 LRGASP cDNA PacBio alignments rep1 + rep3 (ENCODE
long-read pipeline, minimap2 -ax splice -uf), read ends and the E1 rules unchanged (W = 100; supported n_link >= 2;
competing n_link == 0; group needs >= 1 supported, >= 1 competing, cov >= 10).  Methods: random, E0 (K by LOCO), E1, E2,
E4 (conditional logits, C = 1, fitted on the 14 H1 training chromosomes), G8 (strongest QuantSeq end, zero training),
E3 (frozen v1 model, 'true vs wrong').  Strongest baseline B = best LOCO Top-1 among E0-E2.
Verdict on the 9 H1 test chromosomes (paired 1 Mb block bootstrap, 2,000, seed 0):
  D1  GO: E3 or E4 - B >= +0.10 and CI low > 0;  STOP: E3 and E4 - B CI high < +0.05;  else INCONCLUSIVE
  D2  E4 - G8 CI high < +0.05 (learning does not beat the strongest end)
  D3  E3 - G8 CI high < 0     (the frozen region model is worse than the strongest end)
  overall: REPLICATED (D1 STOP, D2, D3) / PARTIAL (D1 STOP, one of D2 D3) / NOT_REPLICATED (D1 GO, or E3 - G8 CI low > 0)
           / INSUFFICIENT (test groups < 60) / INCONCLUSIVE.
Feasibility (training chromosomes only): groups < 103 -> stop, the test is not read.
  e1h1.py --mode dev | freeze | check | test
"""
import argparse
import json
import os
import re
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import auth_lib as A                       # noqa: E402
import e1_dev as ED                        # noqa: E402
import e1_labels as EL                     # noqa: E402
import v1_lib as V                         # noqa: E402

ROOT = A.ROOT
OUT = f"{ROOT}/outputs/AUTH_E1H1"
BAMD = f"{ROOT}/data/v1/h1/bam"
BAMS_MAIN = (f"{BAMD}/ENCFF213XDA.bam", f"{BAMD}/ENCFF250BDM.bam")          # rep1, rep3
BAM_REP2 = f"{BAMD}/ENCFF281VKZ.bam"
SAMTOOLS = EL.SAMTOOLS
TRAIN, TEST = V.TRAIN, V.H1_TEST
WINDOWS = (50, 100, 200)
GATE_TRAIN, MIN_TEST = 103, 60
METHODS = ("E0", "E1", "E2", "G8", "E3", "E4")
FROZEN, RESULT = f"{OUT}/FROZEN", f"{OUT}/RESULT.json"
REQUIRED = ("scripts/auth/e1h1.py", "scripts/auth/e1_dev.py", "scripts/auth/e1_labels.py", "scripts/auth/v1_lib.py",
            "scripts/auth/v1_check.py", "scripts/auth/auth_lib.py", "scripts/auth/auth_truth.py", "docs/auth/e1/PLAN_E1_H1.md",
            "outputs/AUTH_V1/dev/MODEL_V1.json", "outputs/AUTH_E1H1/dev/MODEL.json", "outputs/AUTH_E1H1/dev/DEV.json",
            "outputs/AUTH_E1H1/FEASIBILITY.json")
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
SIG = A.FI["log_quant_signal"]


# ------------------------------------------------------------------ reads and labels
def read_ends(bams, c, strict=False):
    """{strand: (5' ends sorted, 3' ends)} pooled over BAMs (e1_labels.read_ends rules; strict = WTC11 G9 filters)."""
    A.guard(c)
    out = {"+": ([], []), "-": ([], [])}
    for bam in bams:
        cmd = [SAMTOOLS, "view", "-F", "2308"] + (["-q", "30"] if strict else []) + [bam, c]
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
        for line in p.stdout:
            f = line.rstrip("\n").split("\t")
            flag, pos, cig = int(f[1]), int(f[3]), CIG.findall(f[5])
            if strict:
                fa = next((float(t[5:]) for t in f[11:] if t.startswith("fA:f:")), 0.0)
                if fa > 0.5 or (cig[0][1] == "S" and int(cig[0][0]) > 30) or (cig[-1][1] == "S" and int(cig[-1][0]) > 30):
                    continue
            end = pos + sum(int(n) for n, op in cig if op in "MDN=X") - 1
            if flag & 16:
                out["-"][0].append(end)
                out["-"][1].append(pos)
            else:
                out["+"][0].append(pos)
                out["+"][1].append(end)
        assert p.wait() == 0, bam
    res = {}
    for st, (a, b) in out.items():
        a, b = np.asarray(a, np.int64), np.asarray(b, np.int64)
        o = np.argsort(a, kind="stable")
        res[st] = (a[o], b[o])
        assert np.all(res[st][0][:-1] <= res[st][0][1:])
    return res


def label(P, ends):
    """e1_labels.label_chrom on a given pairs dict and read ends (cov / n_link for W = 50, 100, 200)."""
    keep = P["X"][:, A.FI["pc_same"]] == 0
    n = len(P["s"])
    cov = {w: np.zeros(n, np.int64) for w in WINDOWS}
    link = {w: np.zeros(n, np.int64) for w in WINDOWS}
    for k, st in enumerate(A.STR):
        five, three = ends[st]
        for i in np.nonzero((P["strand"] == k) & keep)[0]:
            t, e = int(P["tss"][i]), int(P["endpos"][i])
            for w in WINDOWS:
                lo, hi = np.searchsorted(five, t - w, "left"), np.searchsorted(five, t + w, "right")
                cov[w][i] = hi - lo
                link[w][i] = int(np.sum(np.abs(three[lo:hi] - e) <= w))
    return {"keep": keep, "strand": P["strand"], "row": P["row"], "tss": P["tss"], "endpos": P["endpos"],
            **{f"cov{w}": cov[w] for w in WINDOWS}, **{f"link{w}": link[w] for w in WINDOWS}}


def unique_link(P, ends, w=100):
    """WTC11 G9 assignment: each read with a 5' end near the TSS counts for at most one end (the nearest within w)."""
    keep = P["X"][:, A.FI["pc_same"]] == 0
    key = P["strand"].astype(np.int64) * 10 ** 9 + P["row"]
    cnt = np.zeros(len(P["s"]), np.int64)
    cov = np.zeros(len(P["s"]), np.int64)
    for k in np.unique(key[keep]):
        idx = np.nonzero((key == k) & keep)[0]
        st = A.STR[int(P["strand"][idx[0]])]
        t = int(P["tss"][idx[0]])
        five, three = ends[st]
        lo, hi = np.searchsorted(five, t - w, "left"), np.searchsorted(five, t + w, "right")
        th = three[lo:hi]
        cov[idx] = len(th)
        if not len(th):
            continue
        d = np.abs(th[:, None] - P["endpos"][idx][None, :])
        best = d.argmin(1)
        ok = d[np.arange(len(th)), best] <= w
        cnt[idx] = np.bincount(best[ok], minlength=len(idx))
    return {"keep": keep, "strand": P["strand"], "row": P["row"], "cov100": cov, "link100": cnt}


def groups(P, L, w=100, min_cov=EL.MIN_COV, chrom=None):
    out = []
    key = L["strand"].astype(np.int64) * 10 ** 9 + L["row"]
    for k in np.unique(key[L["keep"]]):
        g = np.nonzero((key == k) & L["keep"])[0]
        lk, cv = L[f"link{w}"][g], L[f"cov{w}"][g]
        if (lk >= EL.MIN_LINK).any() and (lk == 0).any() and cv.max() >= min_cov:
            out.append({"X": P["X"][g], "rank": P["rank"][g], "y": lk >= EL.MIN_LINK, "cnt": lk, "s": int(P["s"][g[0]]),
                        "ss": P["s"][g], "ee": P["e"][g], "strand": A.STR[int(P["strand"][g[0]])], "chrom": chrom,
                        "cov": int(cv.max())})
    return out


# ------------------------------------------------------------------ methods
def scores(g, M, v1m):
    return {"E1": ED.score_clogit(M["E1"], g), "E2": ED.score_clogit(M["E2"], g), "E4": ED.score_clogit(M["E4"], g),
            "G8": g["X"][:, SIG] - 1e-6 * g["rank"], "E3": A.logit(v1m, g["X"])}


def picks(g, M, v1m):
    sc = scores(g, M, v1m)
    out = {m: int(np.argmax(s)) for m, s in sc.items()}
    out["E0"] = int(ED.pick_e0(g, M["E0_K"]))
    return out, sc


def evaluate(G, M, v1m, chroms, base):
    n = len(G)
    if not n:
        return {"n_groups": 0}
    hit = {m: [] for m in METHODS}
    mrr = {m: [] for m in METHODS if m != "E0"}
    for g in G:
        pk, sc = picks(g, M, v1m)
        for m in METHODS:
            hit[m].append(bool(g["y"][pk[m]]))
        for m in mrr:
            mrr[m].append(ED.rr(g, sc[m]))
    out = {"n_groups": n, "random": float(np.mean([g["y"].mean() for g in G])),
           "top1": {m: float(np.mean(v)) for m, v in hit.items()}, "mrr": {m: float(np.mean(v)) for m, v in mrr.items()}}
    bid = A.block_ids(chroms, {c: A.chrom_len(c) for c in chroms})
    B = np.zeros((len(bid), 1 + len(METHODS)))
    for i, g in enumerate(G):
        b = bid[(g["chrom"], (g["s"] - 1) // A.BLOCK)]
        B[b, 0] += 1
        for j, m in enumerate(METHODS):
            B[b, j + 1] += hit[m][i]
    S = A.boot_weights(len(bid)) @ B
    acc = {m: S[:, j + 1] / S[:, 0] for j, m in enumerate(METHODS)}
    pairs = [(m, base) for m in ("E3", "E4") if m != base] + [("E4", "G8"), ("E3", "G8"), ("E2", "G8"), ("E3", "E4")]
    out["paired"] = {f"{a}-{b}": {"diff": out["top1"][a] - out["top1"][b], "ci95": np.nanpercentile(acc[a] - acc[b], [2.5, 97.5]).tolist()}
                     for a, b in pairs}
    out["ci95"] = {m: np.nanpercentile(acc[m], [2.5, 97.5]).tolist() for m in METHODS}
    return out


def verdict(ev, base):
    if ev["n_groups"] < MIN_TEST:
        return {"overall": "INSUFFICIENT", "reason": f"test groups {ev['n_groups']} < {MIN_TEST}"}
    p = ev["paired"]
    d = {m: p[f"{m}-{base}"] for m in ("E3", "E4")}
    go = any(x["diff"] >= 0.10 and x["ci95"][0] > 0 for x in d.values())
    stop = all(x["ci95"][1] < 0.05 for x in d.values())
    D1 = "GO" if go else "STOP" if stop else "INCONCLUSIVE"
    D2 = bool(p["E4-G8"]["ci95"][1] < 0.05)
    D3 = bool(p["E3-G8"]["ci95"][1] < 0)
    if D1 == "STOP" and D2 and D3:
        overall = "REPLICATED"
    elif D1 == "GO" or p["E3-G8"]["ci95"][0] > 0:
        overall = "NOT_REPLICATED"
    elif D1 == "STOP":
        overall = "PARTIAL"
    else:
        overall = "INCONCLUSIVE"
    return {"overall": overall, "D1": D1, "D2_learning_not_above_strongest_end": D2, "D3_region_model_below_strongest_end": D3,
            "baseline": base, "E3-B": d["E3"], "E4-B": d["E4"], "E4-G8": p["E4-G8"], "E3-G8": p["E3-G8"]}


def strata(G, M, v1m):
    """0 / 1 / >= 2 linked reads: candidate counts, where each method's top pick falls, Top-1 if >= 1 read counts."""
    cand = {"0": 0, "1": 0, "2+": 0}
    top = {m: {"0": 0, "1": 0, "2+": 0} for m in METHODS}
    hit1 = {m: [] for m in METHODS}
    cat = lambda x: "0" if x == 0 else "1" if x == 1 else "2+"   # noqa: E731
    for g in G:
        for x in g["cnt"]:
            cand[cat(int(x))] += 1
        pk, _ = picks(g, M, v1m)
        for m in METHODS:
            top[m][cat(int(g["cnt"][pk[m]]))] += 1
            hit1[m].append(bool(g["cnt"][pk[m]] >= 1))
    n = len(G)
    return {"n_groups": n, "candidates": cand, "top_pick": {m: {k: v / n for k, v in d.items()} for m, d in top.items()} if n else {},
            "top1_if_one_read_counts": {m: float(np.mean(v)) for m, v in hit1.items()} if n else {},
            "random_if_one_read_counts": float(np.mean([(g["cnt"] >= 1).mean() for g in G])) if n else None}


def g11(G, M, v1m):
    tab = {"s50_and_supported": 0, "s50_not_supported": 0, "supported_not_s50": 0, "neither": 0}
    pk_tab = {m: {"supported": 0, "s50": 0} for m in ("E2", "E3", "E4", "G8")}
    cache = {}
    for g in G:
        if g["chrom"] not in cache:
            cache[g["chrom"]] = A.load_truth(g["chrom"])["ts"]
        tr = cache[g["chrom"]]
        s50 = np.zeros(len(g["y"]), bool)
        for j in range(len(g["y"])):
            s, e = int(g["ss"][j]), int(g["ee"][j])
            for _, st, gs, ge in tr:
                if st == g["strand"]:
                    ov = min(e, ge) - max(s, gs) + 1
                    if ov > 0 and ov / (ge - gs + 1) >= 0.5 and ov / (e - s + 1) >= 0.5:
                        s50[j] = True
                        break
        y = g["y"]
        tab["s50_and_supported"] += int((s50 & y).sum())
        tab["s50_not_supported"] += int((s50 & ~y).sum())
        tab["supported_not_s50"] += int((~s50 & y).sum())
        tab["neither"] += int((~s50 & ~y).sum())
        pk, _ = picks(g, M, v1m)
        for m in pk_tab:
            pk_tab[m]["supported"] += int(y[pk[m]])
            pk_tab[m]["s50"] += int(s50[pk[m]])
    return {"candidates": tab, "picks": pk_tab, "n_groups": len(G)}


def lnc_subset(G):
    out, cache = [], {}
    for g in G:
        if g["chrom"] not in cache:
            cache[g["chrom"]] = A.load_truth(g["chrom"])["ts"]
        sup = np.nonzero(g["y"])[0]
        if any(t[1] == g["strand"] and t[2] <= int(g["ee"][j]) and int(g["ss"][j]) <= t[3] for j in sup for t in cache[g["chrom"]]):
            out.append(g)
    return out


# ------------------------------------------------------------------ pairs
def load_all(chroms):
    lib = V.check_values()["h1"]["cage_lib_tags"]
    V.use("h1")
    pc = A.v41_pc(chroms)
    return {c: V.load_pairs("h1", c, pc, lib) for c in chroms}


def build_groups(P, chroms, labels, w=100, min_cov=EL.MIN_COV):
    return [g for c in chroms for g in groups(P[c], labels[c], w, min_cov, c)]


# ------------------------------------------------------------------ modes
def dev():
    t0 = time.time()
    os.makedirs(f"{OUT}/labels", exist_ok=True)
    os.makedirs(f"{OUT}/dev", exist_ok=True)
    P = load_all(TRAIN)
    labels = {}
    for c in TRAIN:
        labels[c] = label(P[c], read_ends(BAMS_MAIN, c))
        np.savez(f"{OUT}/labels/{c}.npz", **labels[c])
    per = {c: {w: len(groups(P[c], labels[c], w, EL.MIN_COV, c)) for w in WINDOWS} for c in TRAIN}
    tot = {w: sum(per[c][w] for c in TRAIN) for w in WINDOWS}
    feas = {"plan": "docs/auth/e1/PLAN_E1_H1.md", "gate_train_min": GATE_TRAIN, "train_groups": tot, "per_chrom": per,
            "expected_test_groups_main": round(tot[100] * 255 / 438, 1), "gate_pass": tot[100] >= GATE_TRAIN}
    json.dump(feas, open(f"{OUT}/FEASIBILITY.json", "w"), indent=1)
    print("feasibility", json.dumps({k: feas[k] for k in ("train_groups", "expected_test_groups_main", "gate_pass")}), flush=True)
    if not feas["gate_pass"]:
        print("FEASIBILITY GATE FAILED: stop, the test is not read")
        return
    G = {c: groups(P[c], labels[c], 100, EL.MIN_COV, c) for c in TRAIN}
    v1m = json.load(open(f"{V.OUTV}/dev/MODEL_V1.json"))["true_vs_wrong"]
    res = {m: {c: [] for c in TRAIN} for m in ("random",) + METHODS}
    kl = {}
    for h in TRAIN:
        tr = [g for c in TRAIN if c != h for g in G[c]]
        K = max(ED.KS, key=lambda K: (np.mean([ED.top1(g, ED.pick_e0(g, K)) for g in tr]), -K))
        kl[h] = K
        Mh = {"E0_K": K, **{m: ED.fit_clogit(tr, ED.FEATS[m]) for m in ("E1", "E2", "E4")}}
        for g in G[h]:
            pk, _ = picks(g, Mh, v1m)
            res["random"][h].append(float(g["y"].mean()))
            for m in METHODS:
                res[m][h].append(bool(g["y"][pk[m]]))
        print(h, len(G[h]), {m: round(float(np.mean(v[h])), 3) if v[h] else None for m, v in res.items()}, flush=True)
    allg = [g for c in TRAIN for g in G[c]]
    pooled = {m: float(np.mean([x for c in TRAIN for x in v[c]])) for m, v in res.items()}
    base = max(("E0", "E1", "E2"), key=lambda m: pooled[m])
    kfin = max(ED.KS, key=lambda K: (np.mean([ED.top1(g, ED.pick_e0(g, K)) for g in allg]), -K))
    fin = {m: ED.fit_clogit(allg, ED.FEATS[m]) for m in ("E1", "E2", "E4")}
    model = {"plan": "docs/auth/e1/PLAN_E1_H1.md", "cell": "h1", "window": 100, "min_link": EL.MIN_LINK, "min_cov": EL.MIN_COV,
             "E0_K": kfin, **fin, "E3": "outputs/AUTH_V1/dev/MODEL_V1.json true_vs_wrong", "strongest_baseline": base,
             "bams_main": [os.path.basename(b) for b in BAMS_MAIN], "train": list(TRAIN),
             "created": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    json.dump(model, open(f"{OUT}/dev/MODEL.json", "w"), indent=1)
    devres = {"n_groups_train": len(allg), "n_candidates_mean": float(np.mean([len(g["y"]) for g in allg])),
              "n_supported_mean": float(np.mean([g["y"].sum() for g in allg])), "loco_top1": pooled,
              "loco_top1_per_chrom": {m: {c: (float(np.mean(v[c])) if v[c] else None) for c in TRAIN} for m, v in res.items()},
              "E0_K_loco": kl, "E0_K_final": kfin, "strongest_baseline": base,
              "coef_standardised": {m: dict(zip(fin[m]["cols"], fin[m]["w"])) for m in fin},
              "converged": {m: fin[m]["converged"] for m in fin}, "seconds": round(time.time() - t0, 1)}
    json.dump(devres, open(f"{OUT}/dev/DEV.json", "w"), indent=1, default=float)
    print(json.dumps({k: devres[k] for k in ("n_groups_train", "loco_top1", "strongest_baseline", "E0_K_final")}, indent=1))


def check_frozen():
    assert os.path.exists(FROZEN), "outputs/AUTH_E1H1/FROZEN missing"
    fz = json.load(open(FROZEN))
    assert all(p in fz for p in REQUIRED), "FROZEN incomplete"
    bad = [p for p, h in fz.items() if A.sha256(f"{ROOT}/{p}") != h]
    assert not bad, f"changed since the freeze: {bad}"
    assert not os.path.exists(RESULT), "the E1-H1 test has already been read once"
    return fz


def test():
    t0 = time.time()
    fz = check_frozen()
    print("FROZEN ok:", len(fz), flush=True)
    with open(f"{OUT}/test_attempts.log", "a") as fh:
        fh.write(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()) + " --mode test started\n")
    A.open_test()
    M = json.load(open(f"{OUT}/dev/MODEL.json"))
    v1m = json.load(open(f"{V.OUTV}/dev/MODEL_V1.json"))["true_vs_wrong"]
    base = M["strongest_baseline"]
    P = load_all(TEST)
    os.makedirs(f"{OUT}/labels_test", exist_ok=False)
    lab, lab3, labs = {}, {}, {}
    for c in TEST:
        e_main = read_ends(BAMS_MAIN, c)
        lab[c] = label(P[c], e_main)
        np.savez(f"{OUT}/labels_test/{c}.npz", **lab[c])
        lab3[c] = label(P[c], read_ends(BAMS_MAIN + (BAM_REP2,), c))
        labs[c] = unique_link(P[c], read_ends(BAMS_MAIN, c, strict=True))
        print("labels", c, flush=True)
    G = build_groups(P, TEST, lab)
    main_ev = evaluate(G, M, v1m, TEST, base)
    out = {"plan": "docs/auth/e1/PLAN_E1_H1.md", "chroms": list(TEST), "baseline": base, "main": main_ev,
           "verdict": verdict(main_ev, base),
           "window50": evaluate(build_groups(P, TEST, lab, 50), M, v1m, TEST, base),
           "window200": evaluate(build_groups(P, TEST, lab, 200), M, v1m, TEST, base),
           "cov30": evaluate(build_groups(P, TEST, lab, 100, 30), M, v1m, TEST, base),
           "strict_labels": evaluate(build_groups(P, TEST, labs), M, v1m, TEST, base),
           "three_replicates": evaluate(build_groups(P, TEST, lab3), M, v1m, TEST, base),
           "lnc_subset": evaluate(lnc_subset(G), M, v1m, TEST, base),
           "strata_0_1_2": strata(G, M, v1m), "G11": g11(G, M, v1m),
           "per_chrom": {c: evaluate([g for g in G if g["chrom"] == c], M, v1m, [c], base) for c in TEST},
           "group_stats": {"cand_mean": float(np.mean([len(g["y"]) for g in G])) if G else None,
                           "supported_mean": float(np.mean([g["y"].sum() for g in G])) if G else None,
                           "cov_median": float(np.median([g["cov"] for g in G])) if G else None},
           "frozen": fz}
    out["seconds"] = round(time.time() - t0, 1)
    json.dump(out, open(RESULT, "x"), indent=1, default=float)
    print(json.dumps({"verdict": out["verdict"], "top1": main_ev.get("top1"), "n": main_ev["n_groups"], "random": main_ev.get("random")},
                     indent=1, default=float))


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
