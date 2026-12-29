"""Referee check of R6-ORD / R6-GOOD8 certificates, independent of the attack scripts.
Relations are re-generated here from their meaning (labels, not index pairs), the stored multipliers are only used as numbers.
Exact test: positive definiteness by leading principal minors (Bareiss, integers after clearing denominators), not LDL^T.
Then every single relation is tested on real Gram matrices of all test realizations (incl. complex / degenerate / split ones)."""
import os, sys, json, itertools
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
from fractions import Fraction as Fr
from math import gcd
D19 = '/home/user/threecontext/search/minimality_work/round6/d19/'

def minors_positive(S):
    """all leading principal minors > 0, integer Bareiss"""
    n = len(S); L = 1
    for r in S:
        for v in r: L = L*v.denominator//gcd(L, v.denominator)
    M = [[int(v*L) for v in r] for r in S]; prev = 1; out = []
    for k in range(n):
        p = M[k][k]; out.append(p)              # = k+1-st leading minor of L*S
        if p <= 0: return False, out
        for i in range(k+1, n):
            for j in range(k+1, n):
                num = M[i][j]*p - M[i][k]*M[k][j]; assert num % prev == 0; M[i][j] = num//prev
        prev = p
    return True, out

def relations_multi(m, arcs):
    """list of (name, {(label,label): coeff}); labels: 'psi', ('x',i), ('Y',i), ('Z',i)"""
    R = []
    for i in range(m):
        x, y, z = ('x', i), ('Y', i), ('Z', i)
        R += [("<psi|x>=|x|^2", {('psi', x): 1, (x, x): -1}), ("<psi|Yx>=|x|^2", {('psi', y): 1, (x, x): -1}), ("<psi|Zx>=|x|^2", {('psi', z): 1, (x, x): -1}),
              ("<x|Yx>=|Yx|^2", {(x, y): 1, (y, y): -1}), ("<x|Zx>=|Zx|^2", {(x, z): 1, (z, z): -1}), ("<Yx|Zx>=0", {(y, z): 1})]
        for j in range(m):
            if i < j: R += [("<x|x'>=0", {(x, ('x', j)): 1})]
            if i != j: R += [("<x|Yx'>=<Yx|Yx'>", {(x, ('Y', j)): 1, (y, ('Y', j)): -1}), ("<x|Zx'>=<Zx|Zx'>", {(x, ('Z', j)): 1, (z, ('Z', j)): -1})]
    for (i, j) in arcs: R += [("ARC", {(('Y', i), ('Z', j)): 1})]
    return R

def relations_ord():
    x, xp = ('x', 0), ('x', 1); Y, Z, Yp, Zp = ('Y', 0), ('Z', 0), ('Y', 1), ('Z', 1); p = 'psi'
    return [("", {(p, x): 1, (x, x): -1}), ("", {(p, xp): 1, (xp, xp): -1}), ("", {(x, xp): 1}),
            ("", {(p, Y): 1, (x, x): -1}), ("", {(p, Z): 1, (x, x): -1}), ("", {(p, Yp): 1, (xp, xp): -1}), ("", {(p, Zp): 1, (xp, xp): -1}),
            ("", {(x, Y): 1, (Y, Y): -1}), ("", {(x, Z): 1, (Z, Z): -1}), ("", {(xp, Yp): 1, (Yp, Yp): -1}), ("", {(xp, Zp): 1, (Zp, Zp): -1}),
            ("", {(x, Yp): 1, (xp, Y): -1}), ("", {(Y, Yp): 1, (xp, Y): -1}), ("", {(x, Zp): 1, (xp, Z): -1}), ("", {(Z, Zp): 1, (xp, Z): -1}),
            ("", {(Y, Z): 1}), ("", {(Yp, Zp): 1}), ("ARC", {(Y, Zp): 1})]

def smat(m, rel, lam, mu):
    lab = ['psi'] + [('x', i) for i in range(m)] + [('Y', i) for i in range(m)] + [('Z', i) for i in range(m)]; ix = {l: k for k, l in enumerate(lab)}
    n = len(lab); S = [[Fr(0)]*n for _ in range(n)]; S[0][0] = mu
    for i in range(m): S[ix[('x', i)]][ix[('x', i)]] -= 1
    assert len(rel) == len(lam), (len(rel), len(lam))
    for l, (_, A) in zip(lam, rel):
        for (a, b), v in A.items():
            i, j = ix[a], ix[b]
            if i == j: S[i][i] -= l*v
            else: S[i][j] -= l*v/2; S[j][i] -= l*v/2
    return lab, S

CASES = {"pair": (2, [(0, 1)], Fr(8, 45)), "2-star chain": (3, [(0, 1), (1, 2)], Fr(4, 15)), "2-star out": (3, [(1, 0), (1, 2)], Fr(4, 15)),
         "triangle cyclic": (3, [(0, 1), (1, 2), (2, 0)], Fr(1, 4)), "triangle transit": (3, [(0, 1), (1, 2), (0, 2)], Fr(1, 4))}
if __name__ == "__main__":
    lam = [Fr(s) for s in json.load(open(D19 + "cert_path.json"))]
    lab, S = smat(2, relations_ord(), lam, Fr(8, 45)); ok, mi = minors_positive(S)
    print("ORD: all leading minors > 0 (integers):", ok, "size", len(S), " multiplier of <Yx|Zx'>:", lam[-1])
    D = json.load(open(D19 + "cert_multi.json")); CERT = {"ORD": (2, relations_ord(), lam, Fr(8, 45), S)}
    for name, (m, arcs, mu) in CASES.items():
        rel = relations_multi(m, arcs); L = [Fr(s) for s in D[name]]; lab, S = smat(m, rel, L, mu); ok, mi = minors_positive(S)
        print("%-17s mu = %-5s total u > %-4s  leading minors > 0: %s (size %d)" % (name, mu, m - 9*mu, ok, len(S))); CERT[name] = (m, rel, L, mu, S)
    # relations and <S,G> on actual Gram matrices
    sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
    import numpy as np, warnings; warnings.filterwarnings("ignore")
    from rlz import base_realizations, extra_realizations, split_realizations, fix_phases, split, blowup, h33, certified
    rng = np.random.default_rng(2024)
    more = []
    H = h33(); pc = blowup("point-C")
    more.append(split(pc, pc.I[0][4], 0.35, name="split of blow-up")); more.append(split(split(H, H.I[0][2], 0.9), H.I[0][2], 0.4, name="triplet of a point (11,12,12)"))
    c1 = certified("10_11_29"); more.append(split(c1, c1.I[0][3], 0.55, name="split of (10,11,29)"))
    worst = {}; low = {}; cnt = 0
    for R in base_realizations() + extra_realizations() + split_realizations() + more:
        fix_phases(R); V = R.V; c = np.abs(V.conj().T @ R.psi)**2; s = (V.conj().T @ R.psi).real
        # apply a random global unitary with complex entries: Gram matrices unchanged but vectors complex
        adj = np.abs(V.conj().T @ V) > 1e-9
        for X in range(3):
            for (Y, Z) in (((X+1) % 3, (X+2) % 3), ((X+2) % 3, (X+1) % 3)):
                pth = adj[np.ix_(R.I[X], R.I[Y])].astype(int) @ adj[np.ix_(R.I[Y], R.I[Z])].astype(int) @ adj[np.ix_(R.I[Z], R.I[X])].astype(int)
                for name, (m, rel, L, mu, S) in CERT.items():
                    Sf = np.array([[float(v) for v in r] for r in S])
                    for _ in range(25):
                        idx = rng.choice(len(R.I[X]), m, replace=False); ev = [R.I[X][i] for i in idx]
                        vec = np.column_stack([R.psi] + [s[e]*V[:, e] for e in ev] + [R.Pi[Y] @ (s[e]*V[:, e]) for e in ev] + [R.Pi[Z] @ (s[e]*V[:, e]) for e in ev])
                        G = (vec.conj().T @ vec).real; ix = {l: k for k, l in enumerate(['psi'] + [('x', i) for i in range(m)] + [('Y', i) for i in range(m)] + [('Z', i) for i in range(m)])}
                        arcs = 0
                        for l, (nm, A) in zip(L, rel):
                            val = sum(v*G[ix[a], ix[b]] for (a, b), v in A.items())
                            if nm == "ARC":
                                arcs += float(l)*val
                                (a, b) = list(A)[0]; i, j = a[1], b[1]
                                if pth[idx[i], idx[j]] == 0: worst["arc zero when no path"] = max(worst.get("arc zero when no path", 0), abs(val))
                            else: worst["linear relations"] = max(worst.get("linear relations", 0), abs(val))
                        lhs = np.sum(Sf*G); worst["<S,G> identity"] = max(worst.get("<S,G> identity", 0), abs(lhs - (float(mu) - c[ev].sum() - arcs)))
                        low[name] = min(low.get(name, 9), lhs); cnt += 1
    print("samples", cnt, {k: "%.1e" % v for k, v in worst.items()}, " min <S,G>:", {k: "%.4f" % v for k, v in low.items()})
