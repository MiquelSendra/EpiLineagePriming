"""Fig. S2C — draw 300 random Yang peak sets matched to the C3 set on accessibility decile.
Run after 02_peak_recovery_and_sets.py and before 05_count_sets_and_null.R.
Output: <ROOT>/yang/random_sets.json
"""
import json, sys
import numpy as np, pandas as pd
sys.path.insert(0, "code/00_utils"); from paths import p

sets = json.load(open(p("yang", "peak_sets.json")))
pt = pd.read_csv(p("yang", "peak_totals.csv"))
pt["dec"] = pd.qcut(pt.total.rank(method="first"), 10, labels=False)
c3 = set(sets["C3"])
need = pt[pt.id.isin(c3)].dec.value_counts().sort_index()
rng = np.random.default_rng(1)
pool = {d: pt[(pt.dec == d) & (~pt.id.isin(c3))].id.values for d in range(10)}
rand = [[x for d, n in need.items() for x in rng.choice(pool[d], size=n, replace=False)]
        for _ in range(300)]
json.dump([list(map(str, r)) for r in rand], open(p("yang", "random_sets.json"), "w"))
print("300 sets of", len(rand[0]), "peaks; deciles", need.to_dict())
