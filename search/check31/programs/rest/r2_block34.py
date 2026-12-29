"""No complete 3x4 block between two tens when the degrees between them are at most five (used by joint_corr_any.py:91,
u <= 2, in the cases with a five between the tens). Own certificates with the relations of r1_own.py; the third context is one
group of free size, so the result holds for any third size, real or complex. Three rows with distinct lists containing the
same four columns have at most one further column each, so two patterns exist."""
import json, time
from itertools import combinations, combinations_with_replacement, permutations
from r1_own import block, prove, combine, definite
t = time.time(); prof = set()
for masks in combinations_with_replacement(range(8), 6):
    if any(4+sum(m >> i & 1 for m in masks) > 5 for i in range(3)): continue
    if any(all((m >> i & 1) == (m >> j & 1) for m in masks) for i, j in combinations(range(3), 2)): continue
    n = [masks.count(i) for i in range(7)]+[4+masks.count(7)]
    prof.add(max(tuple(n[sum(1 << q[j] for j in range(3) if h >> j & 1)] for h in range(8)) for q in permutations(range(3))))
print("patterns", sorted(prof)); out = {}
for n in sorted(prof):
    s = block(n, False); c = prove(s.E, s.P, True)
    if c: assert definite(combine(s.E, s.P, c[1], c[2])) and min(c[2]) >= 0; out[str(n)] = c
    print("  block", n, "EXCLUDED, scale %d" % c[0] if c else "no certificate", round(time.time()-t, 1), flush=True)
# the same for the 3 x 3 blocks with degrees up to five: which ones survive (information only)
json.dump(out, open("r2_block34_cert.json", "w"))
