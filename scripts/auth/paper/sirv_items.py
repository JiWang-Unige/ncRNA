#!/usr/bin/env python3
"""AUTH short paper, Fig. S8: per-item SIRV control of the E0.5 linkage audit (truth transcripts and endpoint-swap
decoys).  E0.5 (15_layered_benchmark/PROTOCOL_E05.md, frozen 4152d2a) saved only the aggregates; this script recomputes
the items with the frozen e05_linkage.py (sha256 checked) -- its ReadIndex, load_sirv_truth and chain_ok, and its SIRV
loop copied unchanged -- on the SIRV reads only, adds the source transcripts of each decoy and the number of supported
introns, and checks every aggregate against E05.json before writing.  Descriptive only; no gate is involved.
  sirv_items.py <e05_linkage.py> <sirv_gtf.gz> <reads.tsv.gz> <E05.json> <out.tsv>
"""
import hashlib
import importlib.util
import json
import sys
from collections import defaultdict

import numpy as np
import pandas as pd

FROZEN_SHA = "ca019e4f32f2d8545685643cc13b7d34ae22c49aa31e45138d79de7234c1871a"


def main():
    script, gtf, reads_tsv, e05_json, out = sys.argv[1:6]
    assert hashlib.sha256(open(script, "rb").read()).hexdigest() == FROZEN_SHA, "e05_linkage.py differs from the frozen version"
    spec = importlib.util.spec_from_file_location("e05_linkage", script)
    E = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(E)
    W = E.W
    reads = pd.read_csv(reads_tsv, sep="\t", dtype={"chrom": str, "strand": str, "r5": np.int64, "r3": np.int64, "chain": str})
    reads = reads[reads["chrom"].str.startswith("SIRV")]
    idx = E.ReadIndex(reads)
    truth = E.load_sirv_truth(gtf)

    def junc_supported(c, s, chain):
        js = [tuple(map(int, x.split("-"))) for x in chain.split(",")]
        return len(js), sum((c, s, a, b) in idx.junc for a, b in js)

    rows = []
    bygene = defaultdict(list)
    for t in truth:
        bygene[t["gene"]].append(t)
    for t in truth:                                   # as e05_linkage.cmd_analyze
        n5, n3, ass, m, j = idx.score(t["chrom"], t["strand"], t["tss"], t["tes"], t["chain"])
        ni, ns = junc_supported(t["chrom"], t["strand"], t["chain"])
        rows.append(dict(kind="truth", gene=t["gene"], tss_from=t["tid"], chain_from=t["tid"], tes_from=t["tid"],
                         chrom=t["chrom"], strand=t["strand"], tss=t["tss"], tes=t["tes"], n_introns=ni,
                         introns_supported=ns, n5=n5, n3=n3, ass=ass, M=m, J=j))
    seen = set()
    for g, ts in bygene.items():                       # decoy loop copied from e05_linkage.cmd_analyze
        for a in ts:
            for b in ts:
                for c in ts:
                    if a is b and b is c:
                        continue
                    tss, ch, tes = a["tss"], b["chain"], c["tes"]
                    st, chrom = b["strand"], b["chrom"]
                    if not E.chain_ok(tss, tes, ch, st):
                        continue
                    if any(abs(t["tss"] - tss) <= W and t["chain"] == ch and abs(t["tes"] - tes) <= W for t in ts):
                        continue
                    key = (chrom, st, tss, ch, tes)
                    if key in seen:
                        continue
                    seen.add(key)
                    n5, n3, ass, m, j = idx.score(chrom, st, tss, tes, ch)
                    ni, ns = junc_supported(chrom, st, ch)
                    rows.append(dict(kind="decoy", gene=g, tss_from=a["tid"], chain_from=b["tid"], tes_from=c["tid"],
                                     chrom=chrom, strand=st, tss=tss, tes=tes, n_introns=ni, introns_supported=ns,
                                     n5=n5, n3=n3, ass=ass, M=m, J=j))
    df = pd.DataFrame(rows)
    tr, dc = df[df["kind"] == "truth"], df[df["kind"] == "decoy"]
    tr_a, dc_m = tr[tr["ass"]], dc[dc["M"]]
    got = dict(n_sirv_reads=int(len(reads)), n_truth=int(len(tr)), n_decoys=int(len(dc)), truth_assessable=int(len(tr_a)),
               truth_J_rate=float(tr_a["J"].mean()), truth_M_rate=float(tr_a["M"].mean()),
               decoy_assessable=int(dc["ass"].sum()), decoy_M=int(len(dc_m)), decoy_M_J_rate=float(dc_m["J"].mean()))
    ref = json.load(open(e05_json))["sirv"]
    bad = {k: (got[k], ref[k]) for k in ref if (abs(got[k] - ref[k]) > 1e-12 if isinstance(ref[k], float) else got[k] != ref[k])}
    assert not bad, f"differs from E05.json: {bad}"
    df.to_csv(out, sep="\t", index=False)
    print(json.dumps({"check_vs_E05": "identical", **got}))


if __name__ == "__main__":
    main()
