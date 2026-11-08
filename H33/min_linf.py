"""Find the realization of H33 with the smallest L-infinity norm, in the convention of h33.py.

Convention (fixed): context A is the identity basis and psi = (1,...,1,0,...,0)/3. What remains free is
  * an orthogonal Q in O(11) acting on coordinates 10..20 (it fixes e_1..e_9, hence A and psi), and
  * for B and C separately, an orthogonal R in O(8) mixing the 8 zero-probability completion vectors.
Every realization with these conventions is of this form (the realization of H33 is unique up to unitaries,
RESULTS.md Theorem 5, and a unitary fixing e_1..e_9 acts on the last 11 coordinates); sign flips of the event
vectors are rays, not new realizations, and do not change any |entry|.

Objective: the largest |entry| of the B and C bases (A is the identity, so its L-infinity norm is 1 regardless).
Lower bound: every line vector g_b has first-nine coordinates <e_a|g_b> = 1/sqrt(12) for the three points a on b,
whatever Q is, so the objective is at least 1/sqrt(12) = 0.288675...

Method: (1) many random starts, each minimizing the smooth surrogate (1/p) log sum |x|^p with p raised in stages,
by L-BFGS over Cayley coordinates of (Q, R_B, R_C); (2) polishing the best starts on the exact max by sequential
linear programming with a trust region (each step is a Cayley rotation, so orthogonality is exact).

Usage: python3 H33/min_linf.py [--starts 64] [--seed 0] [--jobs 4]      -> writes H33/H33_alt.npz
"""
import argparse, os, sys, time
import numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize, linprog

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h33

LB = 1 / np.sqrt(12)
STATE0, BASES0 = h33.canonical()
W = [BASES0[k, :12, 9:] for k in (1, 2)]                     # event parts on coordinates 10..20
N1 = [BASES0[k, 12:, :9] for k in (1, 2)]                    # completion parts on coordinates 1..9
N2 = [BASES0[k, 12:, 9:] for k in (1, 2)]                    # completion parts on coordinates 10..20
SIZES = (11, 8, 8)                                           # Q, R_B, R_C
IU = [np.triu_indices(m, 1) for m in SIZES]
NPAR = sum(len(i[0]) for i in IU)


def entries(Q, RB, RC):
    out = []
    for c, R in enumerate((RB, RC)):
        out += [W[c] @ Q, R @ N1[c], R @ N2[c] @ Q]
    return out


def flat(blocks):
    return np.concatenate([b.ravel() for b in blocks])


def bases_of(Q, RB, RC):
    M = np.eye(h33.D); M[9:, 9:] = Q
    B = BASES0.copy()
    for k, R in ((1, RB), (2, RC)):
        B[k, :12] = BASES0[k, :12] @ M
        B[k, 12:] = R @ BASES0[k, 12:] @ M
    return B


def split(s):
    out, i = [], 0
    for m, iu in zip(SIZES, IU):
        S = np.zeros((m, m)); k = len(iu[0]); S[iu] = s[i:i + k]; S -= S.T; out.append(S); i += k
    return out


def cayley(S):
    I = np.eye(len(S)); inv = np.linalg.inv(I - S)
    return inv @ (I + S), inv


def point(base, s):
    return [X0 @ cayley(S)[0] for X0, S in zip(base, split(s))]


def surrogate(s, base, p):
    Ss = split(s); Cs = [cayley(S) for S in Ss]
    Q, RB, RC = [X0 @ C for X0, (C, _) in zip(base, Cs)]
    blocks = entries(Q, RB, RC)
    m = max(np.abs(b).max() for b in blocks)
    pw = [np.abs(b / m) ** p for b in blocks]
    tot = sum(w.sum() for w in pw)
    val = np.log(m) + np.log(tot) / p
    G = [w / np.where(b == 0, 1, b) / tot for w, b in zip(pw, blocks)]          # d val / d entries
    gQ = np.zeros_like(Q); gR = [np.zeros_like(RB), np.zeros_like(RC)]
    for c, R in enumerate((RB, RC)):
        g1, g2, g3 = G[3 * c:3 * c + 3]
        gQ += W[c].T @ g1 + (R @ N2[c]).T @ g3
        gR[c] += g2 @ N1[c].T + g3 @ (N2[c] @ Q).T
    grad = []
    for X0, S, (C, inv), gX, iu in zip(base, Ss, Cs, [gQ] + gR, IU):
        K = inv.T @ X0.T @ gX @ (C + np.eye(len(S))).T
        grad.append((K - K.T)[iu])
    return val, np.concatenate(grad)


def exact_max(base):
    return np.abs(flat(entries(*base))).max()


def jacobian(base):
    """d entries / d s at s = 0 (Cayley: dX = 2 X dS)."""
    x0 = flat(entries(*base)); cols = []
    for which, (m, iu) in enumerate(zip(SIZES, IU)):
        for a, b in zip(*iu):
            E = np.zeros((m, m)); E[a, b], E[b, a] = 1, -1
            d = [np.zeros_like(X) for X in base]; d[which] = 2 * base[which] @ E
            Q, RB, RC = base; dQ, dRB, dRC = d
            blocks = []
            for c, (R, dR) in enumerate(((RB, dRB), (RC, dRC))):
                blocks += [W[c] @ dQ, dR @ N1[c], dR @ N2[c] @ Q + R @ N2[c] @ dQ]
            cols.append(flat(blocks))
    return x0, np.array(cols).T


def polish(base, iters=400, delta=0.05, tol=1e-13):
    cur = exact_max(base)
    for _ in range(iters):
        x0, J = jacobian(base)
        act = np.abs(x0) > cur - 4 * delta                    # entries that can become active
        A, x = J[act], x0[act]
        # min t  s.t.  +-(x + A s) <= t,  |s_i| <= delta
        Aub = np.block([[A, -np.ones((len(x), 1))], [-A, -np.ones((len(x), 1))]])
        bub = np.r_[-x, x]
        c = np.r_[np.zeros(NPAR), 1.0]
        res = linprog(c, A_ub=Aub, b_ub=bub, bounds=[(-delta, delta)] * NPAR + [(0, None)], method="highs")
        if res.status != 0:
            delta /= 2; continue
        s = res.x[:NPAR]
        trial = point(base, s); val = exact_max(trial)
        if val < cur - 1e-15:
            gain_pred, gain = cur - res.x[-1], cur - val
            base, cur = trial, val
            if gain > 0.75 * gain_pred: delta = min(2 * delta, 0.2)
        else:
            delta /= 2
        if delta < 1e-12 or cur - LB < tol:
            break
    return base, cur


def haar(rng, m):
    Z = rng.standard_normal((m, m)); Q, R = np.linalg.qr(Z)
    return Q * np.sign(np.diag(R))


def run_start(seed):
    rng = np.random.default_rng(seed)
    base = [haar(rng, m) for m in SIZES]
    for p in (4, 8, 16, 32, 64, 128, 256):
        res = minimize(surrogate, np.zeros(NPAR), args=(base, p), jac=True, method="L-BFGS-B",
                       options={"maxiter": 3000, "gtol": 1e-12, "ftol": 1e-15})
        base = point(base, res.x)
    return exact_max(base), seed, base


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--starts", type=int, default=64)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    ap.add_argument("--polish", type=int, default=0, help="number of best starts to polish (0 = all)")
    ap.add_argument("--out", default=os.path.join(h33.HERE, "H33_alt.npz"))
    a = ap.parse_args()
    t0 = time.time()
    seeds = [a.seed * 100003 + i for i in range(a.starts)]
    with Pool(a.jobs) as pool:
        found = sorted(pool.map(run_start, seeds), key=lambda r: r[0])
    vals = np.array([f[0] for f in found])
    print(f"{a.starts} smooth starts in {time.time() - t0:.0f}s: best {vals[0]:.9f}, median {np.median(vals):.6f}, "
          f"worst {vals[-1]:.6f}  (lower bound 1/sqrt12 = {LB:.9f})")
    with Pool(a.jobs) as pool:
        pol = sorted(pool.starmap(polish, [(f[2],) for f in found[:a.polish or None]]), key=lambda r: r[1])
    print("polished:", " ".join(f"{v:.12f}" for _, v in pol))
    base, val = pol[0]
    bases = bases_of(*base)
    worst = h33.verify(STATE0, bases)
    tot, ev = h33.linf(bases)
    h33.save(a.out, STATE0, bases, linf=tot, linf_events=ev, lower_bound=LB)
    print(f"wrote {os.path.relpath(a.out)}: verified to {worst:.1e}; L-infinity of B, C bases {tot:.12f} "
          f"(events only {ev:.12f}); gap to lower bound {tot - LB:.2e}; {time.time() - t0:.0f}s total")


if __name__ == "__main__":
    main()
