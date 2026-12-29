"""Sanity test of the rows behind C3/C4 (own rows of c34_two_step.own, sizes adapted) on three real positive examples
(sizes (9,12,12), (10,13,13), (10,20,21)): equations = 0, rows >= 0, blocks positive semidefinite; and the inequality C4."""
import sys, random, re
import numpy as np
sys.dont_write_bytecode = True
R = "../../../"
sys.path[:0] = [R + "unequal", R + "degree30"]
import control
from audit_h33 import h33, refined_h33
src = open("c34_two_step.py").read().split("def translate")[0].replace("10 - k", "nT - k").replace("n = 10", "n = nT")
src = re.sub(r"def own\(m, k\)", "def own(m, k, nT)", src)
ns = {}; exec(src, ns); own = ns["own"]
random.seed(3)
def vectors(G):
    w, U = np.linalg.eigh(np.array(G, float)); w = np.where(w > 1e-9 * w[-1], w, 0)
    return (U * np.sqrt(w))          # rows = vectors
stat = [0, 0, 0]; low = 0; dev = 0; ratio = -9
for name, f in (("h33", h33), ("asymmetric", control.asymmetric_h33), ("refined", refined_h33)):
    sizes, G = f(); n = sum(sizes); V = vectors([r[:n] for r in G[:n]])
    psi = V[:sizes[0]].sum(0); V = V / np.sqrt(psi @ psi); psi = V[:sizes[0]].sum(0)
    ctx, k0 = [], 0
    for s in sizes: ctx.append(list(range(k0, k0 + s))); k0 += s
    assert all(np.allclose(V[c].sum(0), psi) for c in ctx)
    E = V / np.linalg.norm(V, axis=1)[:, None]
    N = np.abs(V @ V.T) > 1e-9
    trials = [(a, x, b, 3 - a - b) for a in range(3) for x in ctx[a] for b in range(3) if b != a]
    random.shuffle(trials)
    for a, x, b, t in trials[:24]:
        Y = [y for y in ctx[t] if N[x, y]]; NB = [z for z in ctx[b] if N[x, z]]
        Z = [z for z in ctx[b] if not N[x, z]]          # Z := B - N_B(x), as in the program
        grp = [[x], [i for i in ctx[a] if i != x], Z, NB, [y for y in ctx[t] if y not in Y], Y]
        F = [V[g].sum(0) for g in grp]; P = [E[g].T @ E[g] for g in grp]
        m, k, nT = len(Z), len(Y), len(ctx[t])
        nodes, eq, pos, blocks = own(m, k, nT)
        def val(q):
            if q == 1: return 1.0
            if q[0] == "p": return F[q[1]] @ F[q[1]]
            if q[0] == "f": return F[q[1]] @ F[q[2]]
            if q[0] == "tau": i, g = q[1:]; return (F[i] @ F[i]) * sum(np.sum((P[g] @ E[e]) ** 2) for e in grp[i])
            (i, g), (j, h) = q[1:]; return (P[g] @ F[i]) @ (P[h] @ F[j])
        ev = lambda f: sum(c * val(q) for q, c in f.items())
        for f in eq: dev = max(dev, abs(ev(f))); stat[0] += 1
        for f in pos: low = min(low, ev(f)); stat[1] += 1
        for B in blocks:
            M = np.array([[ev(f) for f in row] for row in B]); low = min(low, np.linalg.eigvalsh(M)[0]); stat[2] += 1
        # zero entries declared by the rules
        for i, u in enumerate(nodes):
            for v in nodes[:i]:
                if not blocks[0][nodes.index(u)][nodes.index(v)]:
                    dev = max(dev, abs((P[u[1]] @ F[u[0]]) @ (P[v[1]] @ F[v[0]])))
        X, M_ = F[0] @ F[0], F[5] @ F[5]
        assert M_ <= k / 9 + 1e-9
        assert 18 * X + 6 * M_ <= 24 * M_ / (1 + 3 * M_) + 1e-9
print("equations, rows, blocks:", stat, " largest |equation| or forbidden product", dev, " smallest value/eigenvalue", low)
assert dev < 1e-9 and low > -1e-9
