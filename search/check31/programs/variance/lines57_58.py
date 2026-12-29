"""Own test of the rows of joint_list_variance.apply: value of every entry (coordinates evaluated by the independent evaluator)
against the defining vectors, on random complex Hermitian data with the support of maximal triangle-free graphs, and on the three
positive examples (there also signs)."""
import json, sys
import numpy as np
sys.path[:0] = ["../rows/swapped", "../rows/types"]; sys.dont_write_bytecode = True
import load, joint_five
from evalcoord import Values
from config import formal
import joint_list_variance as jlv
import real

def direct(cfg, o):
    """100 * sum over pairs i<j of the real Gram matrix of V_i - V_j, straight from the definition, averaged over the physical orders."""
    X, n = cfg.X, cfg.n
    P = lambda Y: np.diag([1 / cfg.p[k] if k in set(Y) else 0 for k in range(n)]) @ X   # projection in event coordinates
    I = np.eye(n); out = []
    for A, B, C in cfg.orders():
        if (len(A), len(B), len(C)) != o: continue
        PA, PB, PC = P(A), P(B), P(C); V = []
        for i in A:
            f = I[i].astype(complex); nb = sum((I[j] for j in B if cfg.E[i, j]), np.zeros(n)); nc = sum((I[j] for j in C if cfg.E[i, j]), np.zeros(n))
            cols = [nb, nc, PB @ f, PC @ f, PC @ PB @ f, PB @ PC @ f]
            V.append(np.stack([x - PA @ x for x in cols], 1))
        K = np.zeros((6, 6))
        for r in range(len(V)):
            for t in range(r):
                D = V[r] - V[t]; K += 100 * np.real(D.conj().T @ X @ D)
        out.append(K)
    return sum(out) / len(out)

def test(cfg, records, shape, positive):
    s = load.make(records, shape=shape); val = Values(cfg).assign(s)
    old = len(s.ids); worst = 0; n = 0; big = 0
    for o in sorted(s.views):
        if o[1] > o[2]: continue
        M = jlv.matrix(s, o); d = jlv.direction(M); K = direct(cfg, o)
        ev = lambda f: sum(c * val[k] for k, c in f.items() if c); mag = lambda f: sum(abs(c * val[k]) for k, c in f.items() if c)
        for i in range(6):
            for j in range(6):
                worst = max(worst, abs(ev(M[i][j]) - K[i, j]) / (1 + mag(M[i][j]))); n += 1; big = max(big, abs(K[i, j]))
        w = np.array([3, 3, 2, 2, 2, 2]); worst = max(worst, abs(ev(d) - w @ K @ w) / (1 + mag(d)))
        if positive: print("   smallest eigenvalue", o, np.linalg.eigvalsh(K)[0], "scalar", w @ K @ w)
    assert old == len(s.ids)
    print(cfg.name, "entries", n, "largest entry %.3g" % big, "largest relative deviation %.1e" % worst, flush=True)

for name in ("h33", "asym", "refined"):
    sizes, G = real.examples()[name](); c = real.from_gram(sizes, G, name)
    test(c, Values(c).records(), tuple(sorted(c.sizes())), True)
CTX = [list(range(10)), list(range(10, 20)), list(range(20, 31))]
P = json.load(open("../rows/swapped/planted.json")); full = joint_five.records("XYZ"); done = 0
for k, g in enumerate((P[:3] + P[-3:])):
    c = formal(CTX, [tuple(e) for e in g], 900 + k); r = Values(c).records()
    test(c, full if r <= full and k == 0 else r, (10, 10, 11), False)
