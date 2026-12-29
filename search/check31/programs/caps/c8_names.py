"""C8: which coordinates get a bound in unit_rows(cross=True) and in localize?  Names, index ranges and the class whose frequency is used."""
import sys, time
from collections import Counter, defaultdict
sys.dont_write_bytecode = True
R = "../../../unequal"
sys.path.insert(0, R)
import joint_five as jf
from joint_spectral import root
case = sys.argv[1]
t0 = time.time()
s = jf.model(case)
print(case, "built", round(time.time() - t0, 1), "variables", len(s.ids), flush=True)
inv = {j: k for k, j in s.ids.items()}
fam = Counter(); shapes = defaultdict(set)
unit = [inv[j] for j in s.unit_cols]
def label(k):
    if k[:2] == ("spectral", "word"): return "word"
    if len(k) == 4 and k[2] == "cross": return "cross"
    return k[0]
for k in unit:
    fam["unit", label(k)] += 1
print("unit_rows families", dict(fam))
print("longest word", max((k[4] for k in unit if label(k) == "word"), key=len), " words", sorted({k[4] for k in unit if label(k) == "word"}, key=lambda w: (len(w), w)))
print("inc_A index pairs", sorted({k[3:] for k in unit if k[0] == "inc_A"}))
print("cross: pairs (colours, adjacent) ", {(k[1][0], bool(k[1][1]), k[3]) for k in unit if label(k) == "cross"})
n = len(s.pos); jf.localize(s)
rows = s.pos[n:]
names = [k for k in inv.values() if isinstance(k, tuple)]
# every localized row must be K*frequency(o,d) +- x with the class read off the name of x
caps = Counter(); ok = 0
bound = {"word": 1, "inc_A": 1, "simplex": 10, "simplex_energy": 10, "rect_mix": 4}
for f in rows:
    f = {k: v for k, v in f.items() if v}
    r = [k for k in f if inv[k][:3] == ("spectral", "root", "r")]
    x = [k for k in f if k not in r]
    assert len(r) == 1 and len(x) == 1 and abs(f[x[0]]) == 1
    k = inv[x[0]]; o, d = k[2:4] if label(k) == "word" else k[1:3]
    want = min((o, d), ((o[0], o[2], o[1]), d[::-1]))
    assert inv[r[0]] == ("spectral", "root", "r", *want), (k, inv[r[0]])
    assert f[r[0]] == bound[label(k)]
    caps[label(k), f[r[0]]] += 1
    if label(k) == "simplex": shapes["simplex", len(k), k[-1] if len(k) == 6 else k[-2:]].add(1)
    if label(k) == "simplex_energy": shapes["simplex_energy", k[-1]].add(1)
print("localized rows (family, K): number", dict(caps)); print("kinds", sorted(map(str, shapes)))
print("coordinates whose name starts like a bounded family but is not bounded:",
      Counter(k[0] for k in names if k[0] in bound and k not in {inv[x] for f in rows for x in f}))
print("time", round(time.time() - t0, 1))
