#!/usr/bin/env python3
"""Post-hoc analyses for the manuscript (2026-12-04, ChatGPT round 10, docs/auth/discussion_20261124/ROUND10_*).
Frozen models and existing labels only; no verdict is re-decided.  Test chromosomes of each dataset.
  1. Filtering funnel: start groups with >= 1 kept candidate -> local coverage >= 10 -> >= 1 supported end ->
     >= 1 supported and >= 1 competing end (eligible).
  2. Geometry rule (deterministic, no training): among candidate ends whose span contains no other start, the one with
     the strongest 3'-end signal (ties nearest); if every span contains another start, the strongest end overall.
     Paired 1 Mb block bootstrap (2,000, seed 0) against the strongest-end rule G8 and the learned within-start model.
  3. Top-1 by the number of candidate ends per group (2-4, 5-9, >= 10) and by the number of supported ends (1, >= 2).
  4. SIRV joint-supported decoys (E0.5): distance of the decoy ends to the ends of the isoform that donated the intron
     chain; genes involved.
  paper_posthoc2.py -> outputs/AUTH/paper/POSTHOC2.json
"""
import json
import os
import sys

import numpy as np

R = os.path.expanduser("~/ncrna-annot")
sys.path.insert(0, f"{R}/scripts/auth")
import auth_lib as A                       # noqa: E402
import e1_dev as ED                        # noqa: E402
import e1_labels as EL                     # noqa: E402

A.open_test()
OUT = f"{R}/outputs/AUTH/paper/POSTHOC2.json"
CAT_N = ((2, 4), (5, 9), (10, 10 ** 6))


def boot(G, hits, chroms):
    bid = A.block_ids(chroms, {c: A.chrom_len(c) for c in chroms})
    ms = list(hits)
    B = np.zeros((len(bid), 1 + len(ms)))
    for i, g in enumerate(G):
        b = bid[(g["chrom"], (g["s"] - 1) // A.BLOCK)]
        B[b, 0] += 1
        for j, m in enumerate(ms):
            B[b, j + 1] += hits[m][i]
    S = A.boot_weights(len(bid)) @ B
    with np.errstate(invalid="ignore", divide="ignore"):
        return {m: S[:, j + 1] / S[:, 0] for j, m in enumerate(ms)}


def summarise(G, picks, chroms, learned):
    """picks: {method: list of chosen index per group}."""
    hits = {m: [bool(g["y"][p]) for g, p in zip(G, v)] for m, v in picks.items()}
    acc = boot(G, hits, chroms)
    top = {m: float(np.mean(v)) for m, v in hits.items()}
    pr = [("geom", "G8"), ("geom", learned), (learned, "G8")]
    out = {"n_groups": len(G), "top1": top,
           "paired": {f"{a}-{b}": {"diff": top[a] - top[b], "ci95": np.nanpercentile(acc[a] - acc[b], [2.5, 97.5]).tolist()} for a, b in pr},
           "geom_differs_from_G8": int(sum(a != b for a, b in zip(picks["geom"], picks["G8"])))}
    strata = {}
    for lo, hi in CAT_N:
        idx = [i for i, g in enumerate(G) if lo <= len(g["y"]) <= hi]
        strata[f"cand_{lo}_{hi if hi < 10 ** 6 else 'plus'}"] = {"n": len(idx), **{m: (float(np.mean([hits[m][i] for i in idx])) if idx else None) for m in hits},
                                                                 "random": float(np.mean([G[i]["y"].mean() for i in idx])) if idx else None}
    for lab, cond in (("sup_1", lambda g: g["y"].sum() == 1), ("sup_2plus", lambda g: g["y"].sum() >= 2)):
        idx = [i for i, g in enumerate(G) if cond(g)]
        strata[lab] = {"n": len(idx), **{m: (float(np.mean([hits[m][i] for i in idx])) if idx else None) for m in hits},
                       "random": float(np.mean([G[i]["y"].mean() for i in idx])) if idx else None}
    out["strata"] = strata
    return out


def geom_pick(sig, rank, inside):
    ok = np.nonzero(inside == 0)[0]
    pool = ok if len(ok) else np.arange(len(sig))
    s = sig[pool] - 1e-6 * rank[pool]
    return int(pool[int(np.argmax(s))])


def funnel_from(L, keep, w=100):
    key = L["strand"].astype(np.int64) * 10 ** 9 + L["row"]
    n = {"start_groups": 0, "cov_ge10": 0, "has_supported": 0, "eligible": 0}
    for k in np.unique(key[keep]):
        g = np.nonzero((key == k) & keep)[0]
        lk, cv = L[f"link{w}"][g], L[f"cov{w}"][g]
        n["start_groups"] += 1
        if cv.max() >= EL.MIN_COV:
            n["cov_ge10"] += 1
            if (lk >= 2).any():
                n["has_supported"] += 1
                if (lk == 0).any():
                    n["eligible"] += 1
    return n


def wtc11():
    M = json.load(open(f"{EL.OUT}/dev/MODEL_E1.json"))
    AUTHM = json.load(open(f"{A.OUT}/dev/MODEL.json"))["true_vs_wrong"]
    SIG, INS = A.FI["log_quant_signal"], A.FI["log_cage_inside"]
    G, funnel = [], {"start_groups": 0, "cov_ge10": 0, "has_supported": 0, "eligible": 0}
    for c in A.TEST:
        z = np.load(f"{A.OUT}/pairs/{c}.npz")
        L = dict(np.load(f"{EL.OUT}/labels_test/{c}.npz"))
        for k, v in funnel_from(L, L["keep"]).items():
            funnel[k] += v
        for g in EL.groups(L, 100):
            G.append({"X": z["X"][g], "rank": z["rank"][g], "y": L["link100"][g] >= 2, "s": int(z["s"][g[0]]), "chrom": c})
    picks = {"G8": [], "E4": [], "E3": [], "geom": []}
    for g in G:
        picks["G8"].append(int(np.argmax(g["X"][:, SIG] - 1e-6 * g["rank"])))
        picks["E4"].append(int(np.argmax(ED.score_clogit(M["E4"], g))))
        picks["E3"].append(int(np.argmax(A.logit(AUTHM, g["X"]))))
        picks["geom"].append(geom_pick(g["X"][:, SIG], g["rank"], g["X"][:, INS]))
    return {"funnel": funnel, **summarise(G, picks, A.TEST, "E4")}


def h1():
    import v1_lib as V
    import e1h1 as EH
    M = json.load(open(f"{EH.OUT}/dev/MODEL.json"))
    v1m = json.load(open(f"{V.OUTV}/dev/MODEL_V1.json"))["true_vs_wrong"]
    P = EH.load_all(EH.TEST)
    SIG, INS = A.FI["log_quant_signal"], A.FI["log_cage_inside"]
    G, funnel = [], {"start_groups": 0, "cov_ge10": 0, "has_supported": 0, "eligible": 0}
    for c in EH.TEST:
        L = dict(np.load(f"{EH.OUT}/labels_test/{c}.npz"))
        for k, v in funnel_from(L, L["keep"]).items():
            funnel[k] += v
        G += EH.groups(P[c], L, 100, EL.MIN_COV, c)
    picks = {"G8": [], "E4": [], "E3": [], "geom": []}
    for g in G:
        picks["G8"].append(int(np.argmax(g["X"][:, SIG] - 1e-6 * g["rank"])))
        picks["E4"].append(int(np.argmax(ED.score_clogit(M["E4"], g))))
        picks["E3"].append(int(np.argmax(A.logit(v1m, g["X"]))))
        picks["geom"].append(geom_pick(g["X"][:, SIG], g["rank"], g["X"][:, INS]))
    A.OUT = f"{R}/outputs/AUTH"            # v1_lib.use() switched it; block lengths come from the shared seq dir either way
    return {"funnel": funnel, **summarise(G, picks, EH.TEST, "E4")}


def k562():
    import g7_tif as T
    M = json.load(open(f"{T.OUT}/dev/MODEL.json"))
    P, fill, tif, lib = T.prepare(T.TEST, "ctrl")
    res = {}
    for lab, coding in (("noncoding", False), ("with_coding", True)):
        G = [g for c in T.TEST for g in T.groups(P[c], c, coding=coding)]
        funnel = {"start_groups": 0, "cov_ge10": 0, "has_supported": 0, "eligible": 0}
        for c in T.TEST:
            Pc = P[c]
            if "X" not in Pc:
                continue
            keep = np.ones(len(Pc["s"]), bool) if coding else ~Pc["pc_same"]
            for k, v in funnel_from(Pc, keep).items():
                funnel[k] += v
        picks = {"G8": [], "E2t": [], "geom": []}
        for g in G:
            sc = T.scores(g, M)
            picks["G8"].append(int(np.argmax(sc["G8"])))
            picks["E2t"].append(int(np.argmax(sc["E2t"])))
            picks["geom"].append(geom_pick(g["X"][:, 0], g["rank"], np.expm1(g["X"][:, 4])))
        res[lab] = {"funnel": funnel, **summarise(G, picks, T.TEST, "E2t")}
    return res


def sirv():
    import pandas as pd
    d = pd.read_csv(f"{R}/outputs/AUTH/paper/figS_sirv/sirv_items.tsv", sep="\t")
    tr = d[d["kind"] == "truth"].set_index("tss_from")
    dj = d[(d["kind"] == "decoy") & d["M"] & d["J"]].copy()
    dn = d[(d["kind"] == "decoy") & d["M"] & ~d["J"]].copy()

    def near(df):
        out = []
        for _, r in df.iterrows():
            b = tr.loc[r["chain_from"]]
            out.append((abs(int(r["tss"]) - int(b["tss"])), abs(int(r["tes"]) - int(b["tes"]))))
        return np.array(out).reshape(-1, 2)
    a, b = near(dj), near(dn)

    def q(x):
        return np.percentile(x, [10, 50, 90]).tolist() if len(x) else None
    return {"n_joint": int(len(dj)), "n_not_joint": int(len(dn)), "genes_joint": dj["gene"].value_counts().to_dict(),
            "genes_all_M": d[(d["kind"] == "decoy") & d["M"]]["gene"].value_counts().to_dict(),
            "joint_tss_dist_to_chain_donor_q10_50_90": q(a[:, 0]), "joint_tes_dist_to_chain_donor_q10_50_90": q(a[:, 1]),
            "notjoint_tss_dist_q10_50_90": q(b[:, 0]), "notjoint_tes_dist_q10_50_90": q(b[:, 1]),
            "joint_both_ends_within_200nt_of_donor": int(((a[:, 0] <= 200) & (a[:, 1] <= 200)).sum()),
            "notjoint_both_ends_within_200nt_of_donor": int(((b[:, 0] <= 200) & (b[:, 1] <= 200)).sum()),
            "joint_n_introns": dj["n_introns"].value_counts().sort_index().to_dict()}


if __name__ == "__main__":
    res = {"doc": __doc__.split("  paper_posthoc2.py")[0]}
    res["wtc11"] = wtc11()
    print("wtc11", json.dumps({k: res["wtc11"][k] for k in ("funnel", "top1", "paired")}), flush=True)
    res["h1"] = h1()
    print("h1", json.dumps({k: res["h1"][k] for k in ("funnel", "top1", "paired")}), flush=True)
    res["k562"] = k562()
    print("k562", json.dumps({k: {kk: v[kk] for kk in ("funnel", "top1", "paired")} for k, v in res["k562"].items()}), flush=True)
    try:
        res["sirv"] = sirv()
    except Exception as e:                  # pandas lives in another env; reported, not fatal
        res["sirv"] = {"error": repr(e)}
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(res, open(OUT, "w"), indent=1, default=float)
    print("sirv", json.dumps(res["sirv"])[:2000])
