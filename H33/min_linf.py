"""Find the realization of H33 whose B and C matrices have the smallest entries, in the convention of h33.py.

Motivation (experiment): the state is carved as pulses with an intensity modulator, homodyne detection gives the
complex amplitudes, an FPGA multiplies them by the matrix U_k = bases[k].conj() of the measured context, and the
outputs carve new pulses for the SNSPDs. Context A is the identity (no multiplication). The smaller the largest
coefficient of U_B and U_C, the more of the FPGA's fixed-point range the coefficients use.

Convention (fixed): A is the identity basis and psi = (1,...,1,0,...,0)/3. What remains free is
  * a unitary Q acting on coordinates 10..20 (it fixes e_1..e_9, hence A and psi): O(11) or U(11);
  * for B and C separately, a unitary R mixing the 8 zero-probability completion vectors: O(8) or U(8);
  * (complex only) a phase on each of the 24 line events, which changes the ray by nothing.
Every realization with these conventions is of this form: the realization is unique up to unitaries
(RESULTS.md Theorem 5), and a unitary fixing e_1..e_9 acts on the last 11 coordinates only.

Options
  --field  complex | real     complex realizations (default), or real ones as in Perkel/
  --norm   abs | reim         size of a coefficient u: |u| (the L-infinity norm, default), or max(|Re u|, |Im u|),
                              which is what fills a fixed-point complex multiplier (Re and Im stored separately)
  --scope  full | events      all 20 rows of U_B, U_C (default), or only the 12 event rows of each; with "events"
                              the completion rows are optimized afterwards with the event rows fixed
Lower bounds: every line event has three coordinates of modulus 1/sqrt(12) on e_1..e_9, sharing the row's phase,
so the objective is >= 1/sqrt(12) = 0.2887 for "abs" and >= 1/sqrt(24) = 0.2041 for "reim".

Method: (1) many random starts, each minimizing the smooth surrogate (1/p) log sum s(x)^p with p raised in stages,
by L-BFGS over Cayley coordinates of the unitaries (and the phases); (2) polishing every start on the exact max by
sequential linear programming with a trust region (each step is a Cayley rotation, so unitarity is exact).

Usage: python3 H33/min_linf.py [--field complex] [--norm abs] [--scope full] [--starts 32] [--out H33/H33_alt.npz]
"""
import argparse, os, sys, time
import numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize, linprog

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h33

STATE0, BASES0 = h33.canonical()
S9 = [BASES0[k, :12, :9] for k in (1, 2)]                    # event parts on e_1..e_9 (fixed, 1/sqrt12 or 0)
W = [BASES0[k, :12, 9:] for k in (1, 2)]                     # event parts on coordinates 10..20
N1 = [BASES0[k, 12:, :9] for k in (1, 2)]                    # completion parts on coordinates 1..9
N2 = [BASES0[k, 12:, 9:] for k in (1, 2)]                    # completion parts on coordinates 10..20
GROUPS = [("Q", 11, "U"), ("RB", 8, "U"), ("RC", 8, "U"), ("PB", 12, "P"), ("PC", 12, "P")]
EVENT_BLOCKS, COMPL_BLOCKS = (0, 1, 4, 5), (2, 3, 6, 7)      # block order: per context e1, e2, c1, c2
CFG = {}                                                      # set by configure(); read by the workers


def configure(field, norm, scope_blocks, groups):
    """Parameter layout: for each unitary group the Cayley generator S (antisymmetric real part a; for complex
    also symmetric imaginary part b and imaginary diagonal c); for each phase group one angle per row."""
    cx = field == "complex"
    layout = []
    for name, m, kind in GROUPS:
        if name not in groups:
            continue
        if kind == "U":
            iu = np.triu_indices(m, 1)
            layout.append((name, "a", iu, len(iu[0])))
            if cx:
                layout.append((name, "b", iu, len(iu[0])))
                layout.append((name, "c", np.arange(m), m))
        elif cx:
            layout.append((name, "phi", np.arange(m), m))
    CFG.update(cx=cx, norm=norm, blocks=tuple(scope_blocks), layout=layout,
               npar=sum(L[3] for L in layout), dtype=complex if cx else float)


def unpack(s):
    gens, i = {}, 0
    for name, part, idx, k in CFG["layout"]:
        v = s[i:i + k]; i += k
        m = dict((g[0], g[1]) for g in GROUPS)[name]
        if part == "phi":
            gens[name] = v
            continue
        S = gens.setdefault(name, np.zeros((m, m), dtype=CFG["dtype"]))
        if part == "a":
            S[idx] += v; S[idx[::-1]] -= v
        elif part == "b":
            S[idx] += 1j * v; S[idx[::-1]] += 1j * v
        else:
            S[idx, idx] += 1j * v
    return gens


def cayley(S):
    I = np.eye(len(S)); inv = np.linalg.inv(I - S)
    return inv @ (I + S), inv


def point(base, s):
    """Move base = dict(Q, RB, RC, PB, PC) by parameters s."""
    new = dict(base)
    for name, g in unpack(s).items():
        new[name] = base[name] * np.exp(1j * g) if name.startswith("P") else base[name] @ cayley(g)[0]
    return new


def blocks_of(X):
    out = []
    for c, (R, P) in enumerate(((X["RB"], X["PB"]), (X["RC"], X["PC"]))):
        out += [P[:, None] * S9[c], P[:, None] * (W[c] @ X["Q"]), R @ N1[c], R @ N2[c] @ X["Q"]]
    return out


def sizes(blocks):
    return np.concatenate([h33.size(blocks[i], CFG["norm"]).ravel() for i in CFG["blocks"]])


def exact_max(X):
    return sizes(blocks_of(X)).max()


def entry_grad(x, m, p):
    """Weights w = (s(x)/m)^p and d s(x)^p-sum direction, as G = d/dRe + i d/dIm (up to the 1/tot factor)."""
    if CFG["norm"] == "abs":
        a = np.abs(x); w = (a / m) ** p
        return w, w * x / np.where(a == 0, 1, a) ** 2
    u, v = np.real(x), np.imag(x)
    wu, wv = (np.abs(u) / m) ** p, (np.abs(v) / m) ** p
    G = wu / np.where(u == 0, 1, u)
    if CFG["cx"]:
        G = G + 1j * wv / np.where(v == 0, 1, v)
    return wu + (wv if CFG["cx"] else 0), G


def surrogate(s, base, p):
    gens = unpack(s)
    cay = {n: cayley(g) for n, g in gens.items() if not n.startswith("P")}
    X = dict(base)
    for n, g in gens.items():
        X[n] = base[n] * np.exp(1j * g) if n.startswith("P") else base[n] @ cay[n][0]
    blocks = blocks_of(X)
    m = sizes(blocks).max()
    G = [np.zeros_like(b) for b in blocks]; tot = 0.0
    for i in CFG["blocks"]:
        w, g = entry_grad(blocks[i], m, p); tot += w.sum(); G[i] = g
    val = np.log(m) + np.log(tot) / p
    G = [g / tot for g in G]
    gX = {n: np.zeros_like(X[n], dtype=CFG["dtype"]) for n in ("Q", "RB", "RC")}
    gphi = {}
    for c, (rn, pn) in enumerate((("RB", "PB"), ("RC", "PC"))):
        R, P, Q = X[rn], X[pn], X["Q"]
        g1, g2, g3, g4 = G[4 * c:4 * c + 4]
        gX["Q"] = gX["Q"] + (P[:, None] * W[c]).conj().T @ g2 + (R @ N2[c]).conj().T @ g4
        gX[rn] = gX[rn] + g3 @ N1[c].conj().T + g4 @ (N2[c] @ Q).conj().T
        z = (g1.conj() * S9[c]).sum(1) + (g2.conj() * (W[c] @ Q)).sum(1)
        gphi[pn] = -np.imag(z * P)
    K = {}
    for n, (C, inv) in cay.items():
        K[n] = inv.conj().T @ base[n].conj().T @ gX[n] @ (C + np.eye(len(C))).conj().T
    grad = []
    for name, part, idx, k in CFG["layout"]:
        if part == "phi":
            grad.append(gphi[name]); continue
        Kn = K[name]
        if part == "a":
            grad.append(np.real(Kn[idx] - Kn[idx[::-1]]))
        elif part == "b":
            grad.append(np.imag(Kn[idx] + Kn[idx[::-1]]))
        else:
            grad.append(np.imag(Kn[idx, idx]))
    return val, np.concatenate(grad)


def jacobian(X):
    """Entries at X and their derivatives d entries / d s at s = 0 (Cayley: dU = 2 U dS; phases: dP = i P dphi)."""
    x0 = np.concatenate([b.ravel() for b in blocks_of(X)])
    cols = []
    for j in range(CFG["npar"]):
        e = np.zeros(CFG["npar"]); e[j] = 1
        d = {n: np.zeros_like(X[n], dtype=complex) for n in X}
        for n, g in unpack(e).items():
            d[n] = 1j * X[n] * g if n.startswith("P") else 2 * X[n] @ g
        bl = []
        for c, (rn, pn) in enumerate((("RB", "PB"), ("RC", "PC"))):
            R, P, Q, dR, dP, dQ = X[rn], X[pn], X["Q"], d[rn], d[pn], d["Q"]
            bl += [dP[:, None] * S9[c], dP[:, None] * (W[c] @ Q) + P[:, None] * (W[c] @ dQ),
                   dR @ N1[c], dR @ N2[c] @ Q + R @ N2[c] @ dQ]
        cols.append(np.concatenate([b.ravel() for b in bl]))
    return x0, np.array(cols).T


def scope_mask(X):
    return np.concatenate([np.full(b.size, i in CFG["blocks"]) for i, b in enumerate(blocks_of(X))])


def polish(X, iters=600, delta=0.05):
    cur, mask = exact_max(X), scope_mask(X)
    for _ in range(iters):
        x0, J = jacobian(X)
        x0, J = x0[mask], J[mask]
        rows, rhs = [], []
        near = h33.size(x0, CFG["norm"]) > cur - 4 * delta
        if CFG["norm"] == "abs":                               # |x| ~ |x0| + Re(conj(x0)/|x0| dx) <= t
            a = np.abs(x0[near]); ph = (x0[near] / a).conj()
            rows.append(np.real(ph[:, None] * J[near])); rhs.append(-a)
        else:                                                  # +-Re x <= t, +-Im x <= t
            for part in (np.real, np.imag) if CFG["cx"] else (np.real,):
                v, Jv = part(x0[near]), part(J[near])
                rows += [Jv, -Jv]; rhs += [-v, v]
        A = np.vstack(rows); b = np.concatenate(rhs)
        Aub = np.hstack([A, -np.ones((len(A), 1))])
        res = linprog(np.r_[np.zeros(CFG["npar"]), 1.0], A_ub=Aub, b_ub=b,
                      bounds=[(-delta, delta)] * CFG["npar"] + [(0, None)], method="highs")
        if res.status != 0:
            delta /= 2; continue
        trial = point(X, res.x[:-1]); val = exact_max(trial)
        if val < cur - 1e-15:
            if cur - val > 0.75 * (cur - res.x[-1]): delta = min(2 * delta, 0.2)
            X, cur = trial, val
        else:
            delta /= 2
        if delta < 1e-12:
            break
    return X, cur


def haar(rng, m, cx):
    Z = rng.standard_normal((m, m)) + (1j * rng.standard_normal((m, m)) if cx else 0)
    Q, R = np.linalg.qr(Z)
    return Q * (np.diag(R) / np.abs(np.diag(R)))


def smooth(X):
    for p in (4, 8, 16, 32, 64, 128, 256):
        res = minimize(surrogate, np.zeros(CFG["npar"]), args=(X, p), jac=True, method="L-BFGS-B",
                       options={"maxiter": 3000, "gtol": 1e-12, "ftol": 1e-15})
        X = point(X, res.x)
    return X


def run_start(args):
    seed, cfg = args
    configure(*cfg)
    rng = np.random.default_rng(seed)
    X = {n: haar(rng, m, CFG["cx"]) for n, m, k in GROUPS if k == "U"}
    for n, m, k in GROUPS:
        if k == "P":
            X[n] = np.exp(2j * np.pi * rng.random(m)) if CFG["cx"] else np.ones(m)
    X = smooth(X)
    rough = exact_max(X)
    X, val = polish(X)
    if cfg[2] == EVENT_BLOCKS:                                   # then the completions, with the events fixed
        configure(cfg[0], cfg[1], COMPL_BLOCKS, ("RB", "RC"))
        X, _ = polish(smooth(X))
    return val, rough, seed, X


def bases_of(X):
    M = np.eye(h33.D, dtype=complex); M[9:, 9:] = X["Q"]
    B = BASES0.astype(complex)
    for k, rn, pn in ((1, "RB", "PB"), (2, "RC", "PC")):
        B[k, :12] = X[pn][:, None] * (BASES0[k, :12] @ M)
        B[k, 12:] = X[rn] @ BASES0[k, 12:] @ M
    return B


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--field", choices=("complex", "real"), default="complex")
    ap.add_argument("--norm", choices=("abs", "reim"), default="abs")
    ap.add_argument("--scope", choices=("full", "events"), default="full")
    ap.add_argument("--starts", type=int, default=32)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    ap.add_argument("--out", default=os.path.join(h33.HERE, "H33_alt.npz"))
    a = ap.parse_args()
    blocks = EVENT_BLOCKS if a.scope == "events" else EVENT_BLOCKS + COMPL_BLOCKS
    cfg = (a.field, a.norm, blocks, tuple(g[0] for g in GROUPS))
    lb = 1 / np.sqrt(12) if a.norm == "abs" else 1 / np.sqrt(24)
    if a.field == "real":
        lb = 1 / np.sqrt(12)
    t0 = time.time()
    with Pool(a.jobs) as pool:
        found = sorted(pool.map(run_start, [(a.seed * 100003 + i, cfg) for i in range(a.starts)]),
                       key=lambda r: r[0])
    vals = np.array([f[0] for f in found])
    print(f"{a.field} {a.norm} {a.scope}: {a.starts} starts in {time.time() - t0:.0f}s; objective after polishing: "
          f"best {vals[0]:.12f}, median {np.median(vals):.9f}, worst {vals[-1]:.9f}; best smooth value "
          f"{min(f[1] for f in found):.9f}; lower bound {lb:.9f}")
    print("all polished values:", " ".join(f"{v:.9f}" for v in vals))
    X = found[0][3]
    bases = bases_of(X)
    if a.field == "real":
        bases = bases.real
    worst = h33.verify(STATE0, bases)
    full = h33.linf(bases, a.norm)
    other = h33.linf(bases, "reim" if a.norm == "abs" else "abs")
    h33.save(a.out, STATE0, bases, field=a.field, norm=a.norm, scope=a.scope, objective=vals[0], lower_bound=lb,
             linf_abs=h33.linf(bases, "abs")[0], linf_reim=h33.linf(bases, "reim")[0])
    print(f"wrote {os.path.relpath(a.out)} (seed {found[0][2]}): verified to {worst:.1e}; "
          f"{a.norm}: all rows {full[0]:.12f}, event rows {full[1]:.12f}; "
          f"{'reim' if a.norm == 'abs' else 'abs'}: all rows {other[0]:.9f}, event rows {other[1]:.9f}; "
          f"{time.time() - t0:.0f}s total")


if __name__ == "__main__":
    main()
