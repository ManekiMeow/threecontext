"""Rebuild one directional model with the author's builder, keep the source line of every row and coordinate.

Usage: build_model.py CASE CERTFILE OUT flags...
Writes OUT.pkl (whole model object with origins) and OUT_use.json (rows per source, rows with nonzero multiplier).
"""
import gzip, json, os, pickle, sys, time
from collections import Counter
R = "../../../unequal"
sys.dont_write_bytecode = True
sys.path.insert(0, R)
sys.setrecursionlimit(100000)
import index_joint as ij
import joint_five
from joint_five_check import finish, parse
case, certfile, out, *flags = sys.argv[1:]
t = time.time()
with ij.trace():
    s = joint_five.model(case)
    print("model", round(time.time() - t, 1), len(s.ids), flush=True)
    args = parse().parse_args([case, *flags])
    finish(s, args)
print("finished", round(time.time() - t, 1), len(s.ids), len(s.eq), len(s.pos), len(s.blocks), flush=True)
cert = json.load(gzip.open(R + "/" + certfile, "rt"))
use, tot = Counter(), Counter()
for kind, bank, key in (("E", s.eq, "equalities"), ("P", s.pos, "nonnegative"), ("G", s.blocks, "factors")):
    assert len(bank) == len(bank.origins) == len(cert[key])
    for o, c in zip(bank.origins, cert[key]):
        k = f"{o[0]}:{o[2]} {o[1]} {kind}"
        tot[k] += 1
        use[k] += int(any(map(any, c)) if kind == "G" else bool(c))
for o in s.columns:
    pass
col = Counter()
for (name, i), o in zip(s.ids.items(), s.columns, strict=True):
    col[f"{o[0]}:{o[2]} {o[1]} V.{ij.column(name)}"] += 1
json.dump({"rows": {k: [use[k], tot[k]] for k in sorted(tot)}, "cols": dict(sorted(col.items()))}, open(out + "_use.json", "w"), indent=0)
with open(out + ".pkl", "wb") as f:
    pickle.dump(s, f, protocol=4)
print("pickled", round(time.time() - t, 1), os.path.getsize(out + ".pkl"))
