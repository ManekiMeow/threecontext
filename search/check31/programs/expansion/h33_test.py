"""Numerical control of the group rows (one_step, pair_five) and of the strict expansion on a genuine realization with a context of ten:
H33 (affine plane of order three, 9+12+12 events) with one point split into two orthogonal events, sizes (10,12,12); real and complex.
Contexts are also merged at random (any merging that creates no triangle) and the split weights are random."""
import sys, random, itertools
import numpy as np
R = "../../../unequal"
sys.path[:0] = [R, R + "/../degree30"]
sys.dont_write_bytecode = True
import pair_five
rng = np.random.default_rng(5); random.seed(5)
pts = [(x, y) for x in range(3) for y in range(3)]
lines = []
for cls, (a, b) in enumerate(((1, 0), (0, 1), (1, 1), (1, 2))):
    for c in range(3):
        lines.append((cls, tuple(i for i, (x, y) in enumerate(pts) if (a * x + b * y) % 3 == c)))
e = [np.array([np.cos(2 * np.pi * k / 3), np.sin(2 * np.pi * k / 3)]) for k in range(3)]
tet = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / np.sqrt(3)


def h33():
    d = 1 + 18 + 3
    psi = np.zeros(d); psi[0] = 1
    A = []
    for a in range(9):
        u = -np.ones(9) / 9; u[a] += 1
        v = np.zeros(d); v[0] = 1 / 3; v[1:19] = np.kron(u, e[0]); A.append(v)
    out = []
    for k in (1, 2):
        X = []
        for cls, T in lines:
            h = -np.ones(9) / 3; h[list(T)] += 1
            v = np.zeros(d); v[0] = 1 / np.sqrt(12); v[1:19] = -np.kron(h, e[k]) / np.sqrt(3); v[19:] = tet[cls] / 2
            X.append(v)
        out.append(X)
    return psi, A, *out


def split(psi, ctx, i, w, cplx):
    """replace the event i by two orthogonal ones of weights w, 1-w, using one new dimension"""
    d = len(psi)
    psi = np.append(psi, 0); ctx = [[np.append(v, 0) for v in X] for X in ctx]
    g = ctx[0][i]; n = np.zeros(d + 1, complex if cplx else float); n[-1] = 1
    ph = np.exp(1j * rng.uniform(0, 6)) if cplx else 1
    a, b = np.sqrt(w), np.sqrt(1 - w)
    ctx[0][i] = a * g + b * ph * n
    ctx[0].insert(i + 1, b * g - a * ph * n)
    return psi, ctx


def realization(cplx):
    psi, A, B, C = h33()
    psi, ctx = split(psi, [A, B, C], random.randrange(9), rng.uniform(.05, .95), cplx)
    if cplx:                                             # a random unitary: the data are genuinely complex
        d = len(psi); U = np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))[0]
        psi, ctx = U @ psi, [[U @ v for v in X] for X in ctx]
    F = [[v * np.vdot(v, psi) for v in X] for X in ctx]
    return psi, F


def adjacency(F):
    return {(X, Y): np.array([[abs(np.vdot(x, y)) > 1e-9 for y in F[Y]] for x in F[X]]) for X in range(3) for Y in range(3) if X != Y}


worst = 0.
cnt = 0
minpos = 1e9; mineig = 1e9
for trial in range(24):
    psi, F = realization(trial % 2)
    assert all(abs(sum(X) - psi).max() < 1e-9 for X in F)
    adj = adjacency(F)
    assert not any((adj[0, 1][i][:, None] & adj[0, 2][i][None, :] & adj[1, 2]).any() for i in range(len(F[0])))
    ev = [[v / np.linalg.norm(v) for v in X] for X in F]
    P = [sum(np.outer(v, v.conj()) for v in X) for X in ev]
    # strict expansion: all S of the ten / of a twelve, T = its non-neighbours
    if trial < 2:
        for X, Y in ((0, 1), (1, 0), (1, 2)):
            n, q = len(F[X]), len(F[Y])
            low = min((n - s) + int(adj[X, Y][list(S)].any(0).sum()) for s in range(1, n) for S in itertools.combinations(range(n), s)
                      if adj[X, Y][list(S)].any(0).sum() < q)
            print("sizes", n, q, "smallest v+m over all zero rectangles", low)
    for k in (2, 3):
        marks = random.sample(range(10), k)
        rest = [i for i in range(10) if i not in marks]
        mask = lambda Y, y: sum(int(adj[0, Y][i][y]) << a for a, i in enumerate(marks))
        cells = [[[y for y in range(len(F[Y])) if mask(Y, y) == m] for m in range(1 << k)] for Y in (1, 2)]
        lst = [[i] for i in marks] + [rest] + cells[0] + cells[1]
        col = [0] * (k + 1) + [1] * (1 << k) + [2] * (1 << k)
        cnts = [[len(c) for c in cells[Y]] for Y in (0, 1)]
        s = pair_five.partition((1,) * k + (10 - k,), cnts[0], cnts[1])
        E = [[ev[c][i] for i in g] for g, c in zip(lst, col)]
        f = [sum((F[c][i] for i in g), np.zeros(len(psi))) for g, c in zip(lst, col)]
        Pr = [sum((np.outer(v, v.conj()) for v in g), np.zeros((len(psi),) * 2)) for g in E]
        node = lambda i, g: f[i] if i == g else Pr[g] @ f[i]
        x = np.zeros(max(s.ids.values()) + 1); x[0] = 1
        for name, j in s.ids.items():
            if name[0] == "p":
                x[j] = np.vdot(f[name[1]], f[name[1]]).real
            elif name[0] == "g":
                x[j] = np.vdot(node(*name[1]), node(*name[2])).real
            elif name[0] == "r":
                i, g = name[1:]
                x[j] = np.vdot(f[i], f[i]).real * sum(np.vdot(Pr[g] @ v, Pr[g] @ v).real for v in E[i])
        val = lambda q: sum(c * x[j] for j, c in q.items())
        worst = max([worst] + [abs(val(q)) for q in s.eq])
        minpos = min([minpos] + [val(q) for q in s.pos])
        for B in s.blocks:
            mineig = min(mineig, np.linalg.eigvalsh(np.array([[val(q) for q in r] for r in B])).min())
        cnt += 1
print("partitions", cnt, "largest equation error", worst, "smallest inequality", minpos, "smallest eigenvalue", mineig)
