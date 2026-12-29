"""Numerical control of the identities used in T1-T3 on genuine realizations: H33 (9+12+12), events split by new orthogonal directions,
random phases and a random unitary (complex).  Not part of any proof."""
import itertools, re, numpy as np
rng = np.random.default_rng(7)
pts = [(x, y) for x in range(3) for y in range(3)]
lines = [(k, [i for i, (x, y) in enumerate(pts) if (a * x + b * y) % 3 == c]) for k, (a, b) in enumerate(((1, 0), (0, 1), (1, 1), (1, 2))) for c in range(3)]
e = [np.array([np.cos(2 * np.pi * k / 3), np.sin(2 * np.pi * k / 3)]) for k in range(3)]; tet = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / np.sqrt(3)
def h33():
    psi = np.zeros(22); psi[0] = 1; A = []; out = []
    for a in range(9):
        u = -np.ones(9) / 9; u[a] += 1; v = np.zeros(22); v[0] = 1 / 3; v[1:19] = np.kron(u, e[0]); A.append(v)
    for k in (1, 2):
        Xk = []
        for c, T in lines:
            h = -np.ones(9) / 3; h[T] += 1; v = np.zeros(22); v[0] = 1 / np.sqrt(12); v[1:19] = -np.kron(h, e[k]) / np.sqrt(3); v[19:] = tet[c] / 2; Xk.append(v)
        out.append(Xk)
    return psi, [A, *out]
def make(splits):
    psi, C = h33(); d = 22 + len(splits); psi = np.r_[psi, np.zeros(d - 22)].astype(complex); C = [[np.r_[v, np.zeros(d - 22)].astype(complex) for v in X] for X in C]
    for t, (c, i) in enumerate(splits):
        n = np.zeros(d, complex); n[22 + t] = 1; g = C[c][i]; w = rng.uniform(.2, .8); ph = np.exp(2j * np.pi * rng.random()); C[c][i] = np.sqrt(w) * g + ph * np.sqrt(1 - w) * n; C[c].append(np.sqrt(1 - w) * g - ph * np.sqrt(w) * n)
    U = np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))[0]
    psi = U @ psi; C = [[U @ v for v in X] for X in C]
    C = [np.array([v * np.exp(-1j * np.angle(np.vdot(v, psi)).conj()) if False else v * (np.vdot(v, psi) / abs(np.vdot(v, psi))) for v in X]) for X in C]
    for X in C: assert np.abs(X.conj() @ X.T - np.eye(len(X))).max() < 1e-9 and (abs((X.conj() @ psi).imag) < 1e-9).all() and ((X.conj() @ psi).real > 0).all()
    return psi, C
src = open('t2_cert.py').read().split("if __name__")[0]
stat = dict(T1=9, cap=9, dual=0, third=9, groups=0, eqs=0, singles=0)
for trial in range(12):
    splits = [(0, int(rng.integers(9)))] + [(int(rng.integers(3)), int(rng.integers(9))) for _ in range(trial % 4)]
    psi, C = make(splits); order = rng.permutation(3); C = [C[i] for i in order]
    pr = [(X.conj() @ psi).real ** 2 for X in C]; E = {(a, b): np.abs(C[a].conj() @ C[b].T) > 1e-9 for a in range(3) for b in range(3) if a != b}
    for i, j, k in itertools.product(*(range(len(X)) for X in C)): assert not (E[0, 1][i, j] and E[1, 2][j, k] and E[0, 2][i, k])
    for a, b, c in itertools.permutations(range(3)):
        A, B, D = C[a], C[b], C[c]; p, q = pr[a], pr[b]; H = E[a, b].astype(float); PC = D.T @ D.conj(); F = A.conj() @ (2 * PC - np.eye(len(psi))) @ B.T; Fr = F.real
        S = 1 - 2 * H; w = np.linalg.eigvalsh((S * q) @ S.T); stat['T1'] = min(stat['T1'], np.sqrt(np.maximum(w, 0)).sum() - 3 * np.sqrt(p).sum())
        I = rng.permutation(len(p))[:9]; w = np.linalg.eigvalsh((S[I] * q) @ S[I].T); stat['T1'] = min(stat['T1'], np.sqrt(np.maximum(w, 0)).sum() - 3 * np.sqrt(p[I]).sum())
        u = H @ q; stat['cap'] = min(stat['cap'], (u * (1 - u) / (1 + 3 * u) - p).min())
        uu, ww, hh, kk = (rng.normal(size=m) for m in (len(p), len(q), len(p), len(q)))
        N = uu[:, None] + ww[None] - (hh[:, None] + kk[None]) * H; stat['dual'] = max(stat['dual'], abs((N * Fr * np.sqrt(p)[:, None] * np.sqrt(q)[None]).sum() - (p @ (uu + hh) + q @ (ww + kk))))
        V = np.r_[A * np.sqrt(p)[:, None], B * np.sqrt(q)[:, None]]; Ga = (V.conj() @ V.T).real; Om = (V.conj() @ PC @ V.T).real; m = np.r_[p, q]; n1 = len(p)
        for x in range(len(m)):
            assert abs(Om[x, :n1].sum() - m[x]) + abs(Om[x, n1:].sum() - m[x]) < 1e-9 and abs((Ga[x, n1:] if x < n1 else Ga[x, :n1]).sum() - m[x]) < 1e-9
        stat['third'] = min(stat['third'], np.linalg.eigvalsh(Ga - Om)[0])
        # groups of T2 for random x,y in A
        for _ in range(4):
            x, y = rng.choice(len(p), 2, replace=False); mk = {}
            for name, t, o in (('b', b, E[a, b]), ('c', c, E[a, c])):
                for j in range(o.shape[1]): mk.setdefault(name + '1230'[(1 if o[x, j] else 0) + (2 if o[y, j] else 0) - 1], []).append((t, j))
            gr = {'x': [(a, x)], 'y': [(a, y)], 'a': [(a, i) for i in range(len(p)) if i not in (x, y)], **mk}; gr = {nm: gr.get(nm, []) for nm in ('x', 'y', 'a', 'b1', 'b2', 'b3', 'b0', 'c1', 'c2', 'c3', 'c0')}
            one = {nm for nm, g in gr.items() if len(g) == 1}; stat['singles'] += len(one); ns = {}
            exec(compile(re.sub(r"single = \{[^}]*\}", "single = " + repr(one), src).replace("print(", "(lambda *a, **k: None)("), 't2', 'exec'), ns)
            f = {nm: sum((np.sqrt(pr[t][i]) * C[t][i] for t, i in g), np.zeros(len(psi), complex)) for nm, g in gr.items()}
            Pg = {nm: sum((np.outer(C[t][i], C[t][i].conj()) for t, i in g), np.zeros((len(psi),) * 2, complex)) for nm, g in gr.items()}
            nm = ns['names']; vec = np.array([Pg[nm[g]] @ f[nm[i]] if i != g else f[nm[i]] for i, g in ns['nodes']]); Gm = (vec.conj() @ vec.T).real; val = {}
            for (s, t), v in ns['X'].items():
                if v is None: stat['groups'] = max(stat['groups'], abs(Gm[s, t]))
                else: val.setdefault(v, []).append(Gm[s, t])
            stat['groups'] = max(stat['groups'], max(max(l) - min(l) for l in val.values()))
            for r, s in ns['eqs']: stat['eqs'] = max(stat['eqs'], abs(sum(k * val[v][0] for v, k in r.items()) - s))
print({k: float(v) for k, v in stat.items()})
print('T1, cap, third: smallest slack (>= 0 up to rounding); dual, groups, eqs: largest defect')
