"""Third arithmetic check of the certificates for contexts (10,10,11) with all degrees in [3,5].

Usage: python3 arithmetic.py CASE [ROUNDS], CASE = 34 X Y Z XY XZ YZ XYZ, YZv (second certificate for YZ), YZ55, XYZ55.
Only the rows (equations, inequalities, Gram blocks) come from the builder in ../unequal. The weighted sum, the bounds of the
variables (derived from the rows alone, integers on a grid of spacing 2^-60) and the comparison are written separately."""
import sys, gzip, json, time
from math import isqrt
from pathlib import Path
R = str(Path(__file__).resolve().parent.parent / 'unequal')
sys.path.insert(0, R); sys.dont_write_bytecode = True
import joint_five, joint_five_check
P = '--localize --cycles --triples --paths --frames'
C = P + ' --conditional --variance'
FLAGS = {'YZ': C + ' --strata', 'YZv': C, 'XYZ': C, '34': '--localize --cycles', 'X': '--localize', 'Y': P, 'Z': P, 'XY': P,
         'XZ': P + ' --conditional --coverage --packing', 'YZ55': P + ' --conditional', 'XYZ55': P + ' --conditional'}
name = sys.argv[1]; case = name.removesuffix('v')
args = joint_five_check.parse().parse_args([case] + FLAGS[name].split())
s = joint_five.model(case)
joint_five_check.finish(s, args)
n = len(s.ids)
clean = lambda f: tuple((j, c) for j, c in sorted(f.items()) if c)
eq = [clean(f) for f in s.eq]; pos = [clean(f) for f in s.pos]
blocks = [[[clean(f) for f in line] for line in b] for b in s.blocks]
for f in eq + pos + [f for b in blocks for line in b for f in line]:
    assert all(type(c) is int and 0 <= j < n for j, c in f)
assert dict(s.one) == {0: 1}
for b in blocks:
    m = len(b); assert all(len(line) == m for line in b) and all(b[i][j] == b[j][i] for i in range(m) for j in range(i))
cert = json.load(gzip.open(f'{R}/joint_five_{case}{"_variance" if name.endswith("v") else ""}.json.gz', 'rt'))
assert set(cert) == {'equalities', 'nonnegative', 'factors'}
y, z, L = cert['equalities'], cert['nonnegative'], cert['factors']
assert len(y) == len(eq) and len(z) == len(pos) and len(L) == len(blocks)
assert all(type(v) is int for v in y) and all(type(v) is int and v >= 0 for v in z)
# weighted sum: sum y_k eq_k + sum z_k pos_k + sum <L L^T, block>
tot = [0] * n
for w, f in list(zip(y, eq)) + list(zip(z, pos)):
    if w:
        for j, c in f: tot[j] += w * c
for low, b in zip(L, blocks):
    m = len(b); assert len(low) == m and all(len(low[i]) == i + 1 and all(type(v) is int for v in low[i]) for i in range(m))
    M = [[sum(low[i][k] * low[j][k] for k in range(min(i, j) + 1)) for j in range(m)] for i in range(m)]
    for i in range(m):
        for j in range(m):
            if M[i][j]:
                for v, c in b[i][j]: tot[v] += M[i][j] * c
print(case, n, 'variables', len(eq), 'equations', len(pos), 'inequalities', len(blocks), 'blocks', flush=True)
const, res = tot[0], tot[1:]
simple = const + 10 * sum(map(abs, res))
print('bound with |x| <= 10:', simple, simple < 0)
# own interval propagation: grid 2^-60, plain re-summation of the other terms, unknown start
K = 1 << 60; INF = None
lo = [INF] * n; hi = [INF] * n; lo[0] = hi[0] = K
def up(c, j):  # upper bound of K*c*x_j
    v = hi[j] if c > 0 else lo[j]
    return None if v is None else c * v
def use(f, extra):  # K * f(x) >= -extra
    ups = [up(c, j) for j, c in f]
    bad = [k for k, u in enumerate(ups) if u is None]
    if len(bad) > 1: return
    whole = sum(u for u in ups if u is not None)
    for k in (bad if bad else range(len(f))):
        j, c = f[k]
        if j == 0: continue
        rest = whole - (ups[k] if ups[k] is not None else 0) + extra   # c*K*x_j >= -rest
        if c > 0:
            v = -(rest // c)                     # x_j >= -rest/c ; floor(rest/c) <= rest/c gives a value too large
            v = -((rest + c - 1) // c)           # round down: -ceil(rest/c)
            if lo[j] is None or v > lo[j]: lo[j] = v
        else:
            d = -c; v = (rest + d - 1) // d      # x_j <= rest/d, rounded up
            if hi[j] is None or v < hi[j]: hi[j] = v
def upper(f):
    a = 0
    for j, c in f:
        u = up(c, j)
        if u is None: return None
        a += u
    return a
neg = lambda f: tuple((j, -c) for j, c in f)
def croot(a):
    r = isqrt(a); return r if r * r == a else r + 1
t0 = time.time()
rounds = int(sys.argv[2]) if len(sys.argv) > 2 else 4
for it in range(rounds):
    for f in pos: use(f, 0)
    for f in eq: use(f, 0); use(neg(f), 0)
    for b in blocks:
        d = []
        for i in range(len(b)):
            use(b[i][i], 0); d.append(upper(b[i][i]))
            for j in range(i):
                if d[i] == 0 or d[j] == 0: e = 0
                elif d[i] is None or d[j] is None: continue
                else: e = croot(d[i] * d[j])
                use(b[i][j], e); use(neg(b[i][j]), e)
    val = const * K; ok = True
    for j, r in enumerate(res, 1):
        if r:
            u = up(r, j)
            if u is None: ok = False; break
            val += u
    print('round', it + 1, 'bound', (val / K if ok else None), 'open', sum(1 for j in range(n) if lo[j] is None or hi[j] is None), f'{time.time()-t0:.0f}s', flush=True)
assert all(a is None or b is None or a <= b for a, b in zip(lo, hi))
big = max(max(abs(a), abs(b)) for a, b in zip(lo, hi) if a is not None and b is not None) / K
print('largest endpoint', big, '| constant', const, '| result', 'CONTRADICTION' if ok and val < 0 else 'no separation')
sys.exit(not (ok and val < 0))
