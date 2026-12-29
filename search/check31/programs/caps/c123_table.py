"""Final value of every single-event cap used at degrees 3..5, recomputed from the separate facts C1, C2, C3 and compared
with joint_screen.upper and joint_density.cap; exact control of C2, C4, C5 on three real examples (rational arithmetic)."""
import sys
from fractions import Fraction as Q
from itertools import product
from types import SimpleNamespace as NS
sys.dont_write_bytecode = True
R = "../../../"
sys.path[:0] = [R + "unequal", R + "degree30"]
import joint_screen, joint_density
def box(N, k): return max(Q(0), 1 - Q(N - k, 9)), min(Q(1), Q(k, 9))
W = {(3, 5): (8, 5, 8), (5, 3): (5, 8, 8), (4, 5): (4, 3, 6), (5, 4): (3, 4, 6), (5, 5): (1, 1, 4)}
W11 = {(5, 3): (5, 8, 8), (5, 4): (5, 8, 8), (5, 5): (3, 4, 6)}           # targets (10, 11)
def sector(T, d):
    w = W.get(d) if T == (10, 10) else W11.get(d) if T == (10, 11) else (lambda v: v and (v[1], v[0], v[2]))(W11.get(d[::-1]))
    w = w or (1, 1, 1); s = sum(w); l, m, n = (Q(u, s) for u in w)
    X, Y = box(T[0], d[0]), box(T[1], d[1])
    return min(Q(10, 9), 10 * max(l * l * x + m * m * y + n * n * (1 - x - y) for x in X for y in Y))
for o in ((10, 10, 11), (10, 11, 10), (11, 10, 10)):
    line = []
    for d in product((3, 4, 5), repeat=2):
        if o[0] == 11 and d == (5, 5): continue
        c = sector(o[1:], d)
        if 3 in d: c = min(c, Q(71, 64))
        assert Q(*joint_density.cap(NS(context_sizes=o), d)) == c
        for (x, i), (y, j) in (((o[1], d[0]), (o[2], d[1])), ((o[2], d[1]), (o[1], d[0]))):
            if y == 10 and x - i == 5:
                c = min(c, Q(132, 125) if j != 4 else Q(1013, 1000))
        assert joint_screen.upper(o, d) == c, (o, d, c, joint_screen.upper(o, d))
        line.append(f"{d}: {c}")
    print(o, "; ".join(line))
# exact control on real examples
import control
from audit_h33 import h33, refined_h33
n3 = t2 = 0; worst3 = worst2 = worstp = Q(0)
for f in (h33, control.asymmetric_h33, refined_h33):
    sizes, G = f(); n = sum(sizes); ctx = []; k = 0
    for s in sizes: ctx.append(range(k, k + s)); k += s
    unit = sum(G[i][i] for i in ctx[0]); p = [Q(G[i][i], unit) for i in range(n)]
    assert all(sum(p[i] for i in c) == 1 for c in ctx)
    N = [{j for j in range(n) if G[i][j] and j != i} for i in range(n)]
    for a, b in product(range(3), repeat=2):
        if a == b: continue
        c = 3 - a - b
        for x in ctx[a]:
            S = N[x] & set(ctx[b])
            M = sum(p[y] for y in S)
            val = 18 * p[x] + 6 * M; assert val <= 24 * M / (1 + 3 * M); t2 += 1
            if len(S) == 3:
                h = {z: len(N[z] & S) for z in ctx[a] if z != x}
                v = 38 * M + 33 * p[x] + Q(128, 25) * sum(Q(k * (k - 1), 2) * p[z] for z, k in h.items())
                worst3 = max(worst3, v); worstp = max(worstp, p[x]); n3 += 1
print("C5 on real examples:", n3, "events with three neighbours, largest left side", worst3, float(worst3), "<= 16;  largest p", worstp)
print("C4 (general form 24M/(1+3M)):", t2, "events ok")
assert worst3 <= 16 and worstp <= Q(71, 640)
