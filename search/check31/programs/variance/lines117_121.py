"""Own test of the rows of joint_list_variance.split (variance with the degree of the root kept): every entry against explicit vectors.
For a root i of A put, everything projected off span A: n_i - W_B/a, m_i - W_C/a, CB f_i, BC f_i and, for each degree pair d,
1[d(i)=d] B f_i and 1[d(i)=d] C f_i. The block is 100 a times the sum over i of their real Gram matrix, averaged over the physical orders."""
import json, sys
import numpy as np
sys.path[:0] = ["../rows/swapped", "../rows/types"]; sys.dont_write_bytecode = True
import load, joint_five
from evalcoord import Values
from config import formal
import joint_list_variance as jlv, joint_quotient
from joint_spectral import degrees
import real

def setup(cfg):
    X, n = cfg.X, cfg.n; I = np.eye(n)
    P = lambda Y: np.diag([1 / cfg.p[k] if k in set(Y) else 0 for k in range(n)]) @ X
    psi = np.zeros(n, complex); psi[cfg.ctx[0]] = 1
    return X, n, I, P, psi

def direct(cfg, o, labels):
    X, n, I, P, psi = setup(cfg); out = []
    for A, B, C in cfg.orders():
        if (len(A), len(B), len(C)) != o: continue
        PA, PB, PC = P(A), P(B), P(C); a = len(A)
        dA = lambda j: sum(cfg.E[j, i] for i in A)
        WB = sum(dA(j) * I[j] for j in B); WC = sum(dA(j) * I[j] for j in C); K = 0
        for i in A:
            f = I[i].astype(complex); d = (sum(cfg.E[i, B]), sum(cfg.E[i, C]))
            nb = sum((I[j] for j in B if cfg.E[i, j]), np.zeros(n)); nc = sum((I[j] for j in C if cfg.E[i, j]), np.zeros(n))
            cols = [nb - WB / a, nc - WC / a, PC @ PB @ f, PB @ PC @ f]
            for l in labels: cols += [PB @ f * (l == d), PC @ f * (l == d)]
            V = np.stack([x - PA @ x for x in cols], 1); K = K + 100 * a * np.real(V.conj().T @ X @ V)
        out.append(K)
    return sum(out) / len(out)

def quotient(cfg, name):
    X, n, I, P, psi = setup(cfg); _, mode, o, d, h, k = name; tot = []
    for A, B, C in cfg.orders():
        if (len(A), len(B), len(C)) != o: continue
        U = [i for i in A if (sum(cfg.E[i, B]), sum(cfg.E[i, C])) == d]; V = [j for j in B if (sum(cfg.E[j, A]), sum(cfg.E[j, C])) == h]
        w = lambda T: 10 * sum((I[i] - cfg.p[i] * psi for i in T), np.zeros(n, complex))
        x, y = ((B, A), (C, A), (B, C))[k]
        tot.append(np.real(np.vdot(P(x) @ w(U), X @ (P(y) @ w(V)))) / 25)
    return sum(tot) / len(tot)

def test(cfg, records, shape, positive):
    s = load.make(records, shape=shape); joint_quotient.apply(s); val = Values(cfg).assign(s)
    for name, i in s.ids.items():
        if name[0] == "quotient": val[i] = quotient(cfg, name)
    first = len(s.pos); old = len(s.ids); M = jlv.split(s); assert old == len(s.ids)
    worst = n = 0; big = 0
    ev = lambda f: sum(c * val[k] for k, c in f.items() if c); mag = lambda f: sum(abs(c * val[k]) for k, c in f.items() if c)
    for scalar, (o, b) in zip(s.pos[first:], M.items(), strict=True):
        lab = degrees(s.views[o]); K = direct(cfg, o, lab); assert K.shape[0] == len(b)
        for i in range(len(b)):
            for j in range(len(b)): worst = max(worst, abs(ev(b[i][j]) - K[i, j]) / (1 + mag(b[i][j]))); n += 1; big = max(big, abs(K[i, j]))
        w = np.array([3, 3, 2, 2] + [x for h, k in lab for x in (20 - 3 * h - 2 * k, 20 - 2 * h - 3 * k)])
        worst = max(worst, abs(ev(scalar) - w @ K @ w) / (1 + mag(scalar)))
        if positive: print("   smallest eigenvalue", o, "%.1e" % np.linalg.eigvalsh(K)[0], "scalar %.4g" % (w @ K @ w))
    print(cfg.name, "entries", n, "largest entry %.3g" % big, "largest relative deviation %.1e" % worst, flush=True)

which = sys.argv[1]
if which == "real":
    for name in ("h33", "asym", "refined"):
        sizes, G = real.examples()[name](); c = real.from_gram(sizes, G, name); test(c, Values(c).records(), tuple(sorted(c.sizes())), True)
else:
    from joint_five import records as catalogue
    CTX = [list(range(10)), list(range(10, 20)), list(range(20, 31))]; full = catalogue(which); k = 0; graphs = []
    P = json.load(open("../rows/swapped/planted.json")); outside = 0
    for line in open(f"../rows/types/graphs_{which}.txt"):
        graphs.append(line)
    from graph_types import read
    def edges(line):
        N = read(line)
        N = N[1]
        return [(i, j) for i in range(31) for j in sorted(N[i]) if i < j]
    cand = [("list", edges(l)) for l in graphs[:40]] + [("planted", [tuple(e) for e in g]) for g in P[:40]]
    for q, (kind, g) in enumerate(cand):
        try: c = formal(CTX, g, 700 + q)
        except AssertionError as e: continue
        r = Values(c).records()
        if not r <= full: outside += 1; continue
        c.name = f"{kind} graph {q}, all {len(full)} types allowed, {len(r)} occur:"
        test(c, full, (10, 10, 11), False); k += 1
        if k == int(sys.argv[2]): break
    print(which, "graphs tested", k, "skipped because a pair type lies outside the catalogue", outside)
