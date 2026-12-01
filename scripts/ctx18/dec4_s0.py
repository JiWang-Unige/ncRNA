"""DEC4 step 0: snHH-seq annotation audit (PROTOCOL_DEC4_S0.md). Mapping fixed after viewing label names only."""
import json, sys
import pandas as pd
import anndata as ad
ANNO = "/home/ji/ncrna-annot/data/ctx18/hhseq/hhseq_all_cell_anno_latest.csv"
DEC = "/home/ji/ncrna-annot/data/ctx18/decima/Supplementary_file_1.h5ad"
MAP = {  # snHH-seq `Type` -> Decima cell_type(s)
    "Macrophage": ["macrophage"], "Fibroblast": ["fibroblast"], "Hepatocyte": ["hepatocyte"],
    "T cell": ["CD4-positive, alpha-beta T cell", "CD8-positive, alpha-beta T cell"],
    "Endothelial cell": ["endothelial cell of vascular tree", "capillary endothelial cell",
                         "blood vessel endothelial cell"],
    "AT2 cell": ["type II pneumocyte"], "AT1 cell": ["type I pneumocyte"],
    "Smooth muscle cell": ["smooth muscle cell"], "Oligodendrocyte": ["Oligodendrocyte"],
    "Oligodendrocyte precursor cell": ["Oligodendrocyte precursor"], "Microglia": ["Microglia"],
    "Astrocyte": ["Astrocyte"], "Inhibitory neuron": ["CGE interneuron", "MGE interneuron"],
    "Neuron": ["neuron"], "Ciliated cell": ["ciliated cell"], "Plasma cell": ["plasma cell"],
    "B cell": ["B cell"], "Goblet cell": ["goblet cell"], "Club cell": ["club cell"],
    "Mast cell": ["mast cell"], "Megakaryocyte": ["megakaryocyte"], "Erythroid": ["erythroid lineage cell"],
    "Myofibroblast": ["myofibroblast cell"], "Granulocyte": ["granulocyte"],
    "Dendritic cell": ["conventional dendritic cell"], "Gastric mucus-secreting cell": ["mucus secreting cell"],
}
# not mapped: Cancer cell, AML progenitor cell (malignant); Unknown, Immune cell, Glandular cell, Epithelial cell,
# Plasma cell/B cell (ambiguous); Kupffer cell (no Decima type; would duplicate macrophage); Excitatory neuron
# (Decima only region-specific); Squamous epithelial, Chief, Parietal, Stellate, Adipocyte, Cholangiocyte,
# Mucosa, Myenteric glia, Mesenchymal, Muscle Cell, Glial cell (no Decima match)
d = pd.read_csv(ANNO, index_col=0, usecols=[0, 2, 5], low_memory=False)
d = d[d.Type.isin(MAP)]
cnt = d.groupby(["patient_id", "Type"]).size().unstack(fill_value=0)
ok = (cnt >= 50)
per = {p: {"n_types_ge50": int(ok.loc[p].sum()), "types": {t: int(v) for t, v in cnt.loc[p].items() if v >= 50}}
       for p in cnt.index}
qual = [p for p in per if per[p]["n_types_ge50"] >= 5]
o = ad.read_h5ad(DEC, backed="r").obs
tr = {t: {c: int((o.cell_type.astype(str) == c).sum()) for c in cs} for t, cs in MAP.items()}
res = {"n_patients_with_mapped": len(per), "qualified": qual, "n_qualified": len(qual),
       "pass": len(qual) >= 8, "per_patient": per, "decima_tracks": tr}
json.dump(res, open(sys.argv[1], "w"), indent=1)
print("done", len(qual), res["pass"])
