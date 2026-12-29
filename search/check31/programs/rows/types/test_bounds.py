"""Pointwise bounds behind joint_cert.unit_rows and joint_five.localize on real positive examples and on random data.

Every bounded coordinate is an average of a root (or pair) quantity with an indicator, so a pointwise bound |x| <= cap
gives |average| <= cap * frequency.  Examples: the three exact Gram matrices of control.py (sizes (9,12,12),
(10,13,13), (10,20,21)), all physical orders, all roots, all words and all incidence entries that occur in the eight
models; random unit vectors and random orthonormal contexts (no orthogonality graph) for the contraction bounds.
"""
import json
import sys
from itertools import permutations
import numpy as np
sys.path.insert(0, ".")
import evalstate as ev
sys.path.insert(0, "../../../../degree30")
import control
from audit_h33 import h33, refined_h33

words = json.load(open("words.json"))
print("words", len(words), "longest", max(map(len, words)))
top = {}


def see(kind, value, cap):
    v = abs(value) / cap
    n, m = top.get(kind, (0, 0.0))
    top[kind] = n + 1, max(m, v)


def example(sizes, gram):
    G = np.array([[float(x) for x in row] for row in gram])
    n = sum(sizes)
    unit = G[n, n]
    W = G[:n, :n] / unit
    p = np.diag(W).copy()
    ctx, k = [], 0
    for a in sizes:
        ctx.append(tuple(range(k, k + a)))
        k += a
    for c in ctx:
        assert abs(p[list(c)].sum() - 1) < 1e-12
        B = W[np.ix_(c, c)]
        assert np.abs(B - np.diag(np.diag(B))).max() < 1e-12
    assert p.min() > 0 and p.max() <= 1 / 9 + 1e-12
    assert np.linalg.eigvalsh(W).min() > -1e-12
    N = [set(j for j in range(n) if abs(W[i, j]) > 1e-12 and not any(i in c and j in c for c in ctx)) for i in range(n)]
    for i in range(n):
        for j in N[i]:
            assert not any(k in N[i] and k in N[j] for k in range(n))
    A = ev.Data(N, p, W, tuple(ctx))
    for q in permutations(range(3)):
        for x in ctx[q[0]]:
            r = ev.root_table(A, x, q)
            fx = A.I[x]
            for u in words:
                v = fx
                for c in reversed(u):
                    v = r["P"][c] @ v
                see("word <= 1", A.dot(fx, v) / p[x], 1)
            for i in range(1, 9):
                for j in range(1, 9):
                    see("inc_A <= 1", r["A"][i, j], 1)
            see("rect_mix <= 4", r["rect_mix"], 4)
            for g in r["groups"]:
                for i in (0, 1):
                    for h in r["groups"]:
                        for j in (0, 1):
                            see("simplex <= 10", 10 * A.dot(r["X"][g, i], r["X"][h, j]), 10)
                see("simplex split <= 10", 10 * r["norm"][g], 10)
                see("simplex split <= 10", 10 * r["E"][g], 10)
                see("simplex_energy U <= 10", 10 * r["U"][g], 10)
            for g, v in r["D"].items():
                see("simplex_energy D <= 10", 10 * v, 10)
            for v in r["Z"]:
                see("simplex_energy Z <= 10", 10 * v, 10)
        # common cells of nonadjacent pairs
        for dest in (0, 1):
            for i in ctx[q[0]]:
                for j in ctx[q[dest]]:
                    if i == j or j in N[i]:
                        continue
                    for k in range(1 + dest, 3):
                        T = [y for y in ctx[q[k]] if y in N[i] and y in N[j]]
                        if T:
                            see("cross <= 1", 10 * A.dot(A.part(T, A.I[i]), A.part(T, A.I[j])), 1)


for name, f in (("h33", h33), ("asymmetric", control.asymmetric_h33), ("refined", refined_h33)):
    sizes, gram = f()
    n = sum(sizes)
    G = [list(r) for r in gram]
    if len(G) == n:  # append the state as the sum of the first context
        G = [r + [sum(r[:sizes[0]])] for r in G]
        last = [sum(G[i][j] for i in range(sizes[0])) for j in range(n)]
        G.append(last + [sum(last[:sizes[0]])])
    example(sizes, G)
    print(name, sizes, "done", flush=True)
for k, (n, m) in top.items():
    print("  %-26s %9d values, largest |value|/cap %.4f" % (k, n, m))
assert all(m <= 1 for _, m in top.values())

# extreme search for the two quadratic bounds with free vectors
rng = np.random.default_rng(5)
best = 0.0
for _ in range(20000):
    d = rng.integers(2, 6)
    f, g = rng.normal(size=(2, d)) + 1j * rng.normal(size=(2, d))
    g = g - f * (f.conj() @ g) / (f.conj() @ f)
    f, g = f / np.linalg.norm(f) / 3, g / np.linalg.norm(g) / 3
    r = rng.integers(1, d)
    Q, _ = np.linalg.qr(rng.normal(size=(d, r)) + 1j * rng.normal(size=(d, r)))
    best = max(best, abs(10 * ((Q.conj().T @ f).conj() @ (Q.conj().T @ g)).real))
print("cross, random projections: largest 10|Re<Pf,Pg>| %.4f <= 5/9 = %.4f" % (best, 5 / 9))
assert best <= 5 / 9 + 1e-12
# rect_mix: largest value of sum t_z x_z with x_z^2/t_z summing to at most t_x
print("rect_mix bound sqrt((10/9)^3*10) = %.4f" % ((10 / 9) ** 3 * 10) ** 0.5)
