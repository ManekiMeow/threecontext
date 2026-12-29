"""Run the certificate builder for one case and keep the rows added by the audited modules.

Usage: python3 build_case.py CASE.  Writes model_CASE.pkl with
  ids   : list of coordinate names
  rows  : {(module, function): {"eq": [...], "pos": [...], "blocks": [...]}}
Nothing of the author's evaluation code is used here, only the builder itself.
"""
import os, sys, pickle, time
import os; R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../../unequal")
sys.path.insert(0, R)
sys.dont_write_bytecode = True
import joint_five

MODS = ["joint_neighbors", "joint_neighbor_projection", "joint_neighbor_center", "joint_neighbor_frame",
        "joint_neighbor_root", "joint_rectangles", "joint_rectangle_cov", "joint_terminal",
        "joint_terminal_projection", "joint_harmonic", "joint_tensor"]
FUN = {"joint_neighbors": ["apply", "weighted"], "joint_rectangles": ["apply", "split"]}
rows = {}

def wrap(mod, name):
    fn = getattr(mod, name)
    def inner(s, *a, **k):
        n = len(s.eq), len(s.pos), len(s.blocks), len(s.ids)
        eq, pos, bl = s.eq, s.pos, s.blocks
        out = fn(s, *a, **k)
        if (mod.__name__, name) == ("joint_neighbors", "weighted"):
            # weighted() ends with dedup(): recorded separately below
            rows[mod.__name__, name] = {"args": (a, k), "blocks": s.blocks[n[2]:], "eq": [], "pos": None}
            return out
        assert s.eq is eq and s.pos is pos
        rows[mod.__name__, name] = {"args": (a, k), "eq": s.eq[n[0]:], "pos": s.pos[n[1]:],
                                    "blocks": s.blocks[n[2]:], "new": len(s.ids) - n[3]}
        return out
    setattr(mod, name, inner)

import importlib
for m in MODS:
    mod = importlib.import_module(m)
    for name in FUN.get(m, ["apply"]):
        wrap(mod, name)

# record the pos rows of joint_neighbors.weighted before its dedup
import joint_neighbors
from unequal import Bank
old_dedup = Bank.dedup
state = {}
def dedup(self):
    f = sys._getframe(1)
    if f.f_code.co_name == "weighted" and f.f_code.co_filename.endswith("joint_neighbors.py"):
        state["pos"] = list(self.pos[state["n"]:])
    return old_dedup(self)
Bank.dedup = dedup
old_weighted = joint_neighbors.weighted
def weighted(s, *a, **k):
    state["n"] = len(s.pos)
    out = old_weighted(s, *a, **k)
    rows["joint_neighbors", "weighted"]["pos"] = state["pos"]
    return out
joint_neighbors.weighted = weighted

case = sys.argv[1]
t = time.time()
s = joint_five.base(case)
print(case, "built", round(time.time() - t, 1), "s", len(s.ids), "ids", len(s.blocks), "blocks", len(s.eq), len(s.pos))
views = {o: [(p.counts, p.colours, p.edges, p.r, p.g, p.cells, p.projections) for p in v.pairs.values()] for o, v in s.views.items()}
with open(f"model_{case}.pkl", "wb") as f:
    pickle.dump({"ids": list(s.ids), "rows": {k: {q: ([dict(x) for x in w] if q in ("eq", "pos") else
                 [[[dict(e) for e in line] for line in b] for b in w] if q == "blocks" else w) for q, w in v.items()} for k, v in rows.items()},
                 "views": {o: [(c, col, e, dict(r), [[dict(x) for x in line] for line in g], cells, pr) for c, col, e, r, g, cells, pr in v] for o, v in views.items()}}, f)
for k, v in rows.items():
    print(k, v["args"], "eq", len(v["eq"]), "pos", len(v["pos"]), "blocks", len(v["blocks"]), "new", v.get("new"), "orders", [len(b) for b in v["blocks"]][:80])
