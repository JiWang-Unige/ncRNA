"""DEC4 step 1 (PROTOCOL_DEC4.md): snHH-seq total-RNA replication of DEC2-H1.  python dec4.py <OUT>"""
import json, os, sys, importlib.util
import numpy as np, pandas as pd, anndata as ad, patsy, scipy.sparse as sp
HH = "/home/ji/ncrna-annot/data/ctx18/hhseq"
DEC = "/home/ji/ncrna-annot/data/ctx18/decima/Supplementary_file_1.h5ad"
OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
NB = 2000; rng = np.random.default_rng(0)
MAP = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "dec4_map.json")))
S0 = json.load(open(f"{OUT}/DEC4_S0.json"))
anno = pd.read_csv(f"{HH}/hhseq_all_cell_anno_latest.csv", index_col=0, usecols=[0, 2, 5], low_memory=False)
anno = anno[anno.Type.isin(MAP)]
dec = ad.read_h5ad(DEC)
obs, var = dec.obs, dec.var
P = np.asarray(dec.layers["preds"], dtype=np.float32)
healthy = (obs.disease.astype(str) == "healthy").values
dpred = {t: P[healthy & obs.cell_type.astype(str).isin(cs).values].mean(0) for t, cs in MAP.items()}
genes = None; rows = []; Y = []; Dm = []
for p in S0["qualified"]:
    a = ad.read_h5ad(f"{HH}/{p}_raw_counts_intron_exon.h5ad")
    X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
    lab = anno.reindex(a.obs_names)
    if genes is None:
        genes = [g for g in var.index if g in set(a.var_names)]
    gi = pd.Index(a.var_names).get_indexer(genes)
    di = var.index.get_indexer(genes)
    for t in sorted(MAP):
        m = (lab.patient_id == p).values & (lab.Type == t).values
        if m.sum() < 50 or np.isnan(dpred[t]).all():
            continue
        s = np.asarray(X[m].sum(0)).ravel()
        cpm = s[gi] / s.sum() * 1e6
        rows.append((p, t, int(m.sum()))); Y.append(cpm); Dm.append(dpred[t][di])
    del a, X
Y = np.vstack(Y).T; Dm = np.vstack(Dm).T  # genes x contexts
ctx = pd.DataFrame(rows, columns=["patient", "type", "n_nuc"])
L = np.log1p(Y)
def center(M):
    M = M.copy()
    for p in ctx.patient.unique():
        ix = (ctx.patient == p).values
        M[:, ix] -= M[:, ix].mean(1, keepdims=True)
    return M
Lc, Dc = center(L), center(Dm)
def pr(x, y):
    x = x - x.mean(1, keepdims=True); y = y - y.mean(1, keepdims=True)
    return (x * y).sum(1) / np.sqrt((x * x).sum(1) * (y * y).sum(1))
v = var.loc[genes]
ok = ((Y >= 1).sum(1) >= 10) & (Lc.std(1) > 0) & v.gene_type.isin(["lncRNA", "protein_coding"]).values & (Dc.std(1) > 0)
G = pd.DataFrame({"gene": np.array(genes)[ok], "is_lnc": (v.gene_type.values[ok] == "lncRNA").astype(int),
                  "dataset": v.dataset.astype(str).values[ok], "log_len": np.log10(v.gene_length.values[ok].astype(float)),
                  "r": pr(Dc[ok], Lc[ok]), "r_unc": pr(Dm[ok], L[ok]),
                  "log_mean": np.log10(Y[ok].mean(1) + 1e-3), "sd": Lc[ok].std(1)})
G.to_csv(f"{OUT}/dec4_genes.tsv.gz", sep="\t", index=False)
ctx.to_csv(f"{OUT}/dec4_contexts.tsv", sep="\t", index=False)
FORM = "r ~ is_lnc + cr(log_mean, df=4) + cr(sd, df=4) + log_len"
def coef(d, form=FORM):
    y, X = patsy.dmatrices(form, d, return_type="dataframe")
    b, *_ = np.linalg.lstsq(X.values, y.values[:, 0], rcond=None)
    return float(b[list(X.columns).index("is_lnc")])
def boot(d, form=FORM):
    c = coef(d, form); ix = np.arange(len(d))
    cb = [coef(d.iloc[rng.choice(ix, len(ix))].reset_index(drop=True), form) for _ in range(NB)]
    return c, [float(np.percentile(cb, 2.5)), float(np.percentile(cb, 97.5))]
H = G[G.dataset.isin(["test", "val"])].reset_index(drop=True)
Tr = G[G.dataset == "train"].reset_index(drop=True)
summ = lambda d: {str(k): {"n": int(len(g)), "median_r": float(g.r.median()), "median_r_unc": float(g.r_unc.median())}
                  for k, g in d.groupby("is_lnc")}
res = {"n_contexts": len(ctx), "n_patients": int(ctx.patient.nunique()), "n_genes_ok": int(ok.sum()),
       "groups_heldout": summ(H), "groups_train": summ(Tr)}
pc_med = float(H[H.is_lnc == 0].r.median())
res["P0"] = {"median_r_pc_heldout": pc_med, "pass": pc_med >= 0.15}
c, ci = boot(H)
verdict = "pass" if (c <= -0.05 and ci[1] < 0) else ("grey" if (c <= -0.02 and ci[1] < 0) else "fail")
res["R1"] = {"coef": c, "ci": ci, "verdict": verdict}
res["report"] = {"train_coef": coef(Tr), "uncentered_coef_heldout": coef(H.assign(r=H.r_unc))}
# per patient
pp = {}
for p in ctx.patient.unique():
    ix = (ctx.patient == p).values
    if ix.sum() < 6: continue
    rp = pr(Dc[ok][:, ix], Lc[ok][:, ix])
    d2 = G.assign(r=rp)[G.dataset.isin(["test", "val"])].dropna().reset_index(drop=True)
    try: pp[p] = coef(d2)
    except Exception: pass
res["report"]["per_patient_coef"] = pp
res["report"]["per_patient_frac_negative"] = float(np.mean([x < 0 for x in pp.values()])) if pp else None
ix = ctx.patient.str.startswith("LUAD").values
rl = pr(Dc[ok][:, ix], Lc[ok][:, ix])
dl = G.assign(r=rl)[G.dataset.isin(["test", "val"])].dropna().reset_index(drop=True)
res["report"]["LUAD_only_coef"] = coef(dl)
if not res["P0"]["pass"]: res["decision"] = "no_power"
elif verdict == "pass": res["decision"] = "replicated"
else: res["decision"] = "not_replicated"
json.dump(res, open(f"{OUT}/DEC4.json", "w"), indent=1)
print("done", res["decision"])
