import sys, collections, numpy as np
sys.path.insert(0, "scripts/auth")
import auth_lib as A, e1_labels as EL
A.open_test()
cnt = collections.Counter(); hits = collections.Counter()
SIG = A.FI["log_quant_signal"]
for c in A.TEST:
    z = np.load(f"{A.OUT}/pairs/{c}.npz"); L = dict(np.load(f"{EL.OUT}/labels_test/{c}.npz"))
    for g in EL.groups(L, 100):
        y = L["link100"][g] >= 2
        p = int(np.argmax(z["X"][g][:, SIG] - 1e-6 * z["rank"][g]))
        b = (c, (int(z["s"][g[0]]) - 1) // A.BLOCK)
        cnt[b] += 1; hits[b] += int(y[p])
import json; json.dump({"doc": "Post hoc 2026-12-04 (mock review): WTC11 E1 test groups per 1-Mb block and strongest-end (G8) hits; explains wide marginal Top-1 CIs.", "n_groups": sum(cnt.values()), "n_blocks": len(cnt), "top": [[b[0], b[1], n, hits[b]] for b, n in cnt.most_common(10)]}, open("outputs/AUTH/paper/BLOCKS_WTC11.json", "w"), indent=1)
