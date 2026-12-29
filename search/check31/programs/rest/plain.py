"""Final model (all rows, with source lines) as plain hashed rows over coordinate names. usage: plain.py XYZ"""
import sys, pickle
from math import gcd
sys.path.insert(0, "../../../unequal"); sys.setrecursionlimit(100000)
import index_joint; index_joint.Traced.extend = list.extend; index_joint.Traced.append = list.append   # origins come with the stored state
s = pickle.load(open(sys.argv[1]+".pkl", "rb"))
names = list(s.ids); out = {"names": names, "E": {}, "P": {}, "G": {}}
def norm(row, eq):
    p = sorted((i, x) for i, x in row.items() if x)
    if not p: return None
    g = gcd(*(x for _, x in p)); g = -g if eq and p[0][1] < 0 else g
    return tuple((i, x//g) for i, x in p)
raw = lambda f: tuple(sorted((i, x) for i, x in f.items() if x))
for kind, bank in (("E", s.eq), ("P", s.pos)):
    for r, o in zip(bank, bank.origins): out[kind][norm(r, kind == "E")] = (o[0].split("/")[-1], o[2])
for b, o in zip(s.blocks, s.blocks.origins): out["G"][hash(tuple(tuple(raw(x) for x in r) for r in b))] = (o[0].split("/")[-1], o[2])
pickle.dump(out, open("../rows/"+sys.argv[1]+"_plain.pkl", "wb")); print({k: len(v) for k, v in out.items()})
