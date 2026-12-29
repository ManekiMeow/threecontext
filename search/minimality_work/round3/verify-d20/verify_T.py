"""Referee checks for D20-3 (Lemma T), D20-4 (Theorem A'), D20-5 (Theorem B'), D20-2 (shape lemma).

Part 1: Lemma T's identities on realizations where (T1)-(T3) hold (the point blow-ups), own code.
Part 2: projector models  C psi (+) 8 common trines (+) tail T = C^3  for (10,11,11) and (10,10,11)/(10,10,10)
        (no events: only the subspace geometry), random complex tails: check (T1), (T2), (T3) <=> X_T Y_T l = 0,
        the formulas B_T C_T l = x1 e1 + g z e2, C_T B_T l = x1 e1 + g x2 c, the block counts of the three pairs,
        and the trace identity tr(A'B'C') = -1 <=> tail trace 0.
"""
import itertools
import numpy as np
from rlz import blowup, base_realizations, extra_realizations, split_realizations

np.set_printoptions(precision=4, suppress=True)
rng = np.random.default_rng(11)


def part1():
    print("PART 1: Lemma T identities on realizations with a 10-event context of rank-1 E-image")
    for R in base_realizations() + extra_realizations() + split_realizations():
        G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-9; np.fill_diagonal(adj, False)
        s = np.sqrt(R.c)
        for k in range(3):
            if len(R.I[k]) != 10: continue
            EA = R.E @ R.Pi[k]; U, S, Vh = np.linalg.svd(EA)
            rank = int((S > 1e-9).sum())
            if rank != 1:
                print("  %s: 10-context %d has E-image rank %d (Lemma T not applicable)" % (R.name, k, rank)); continue
            l = Vh[0].conj(); l = l - R.psi * np.vdot(R.psi, l); l /= np.linalg.norm(l)
            h = R.E @ l                                   # E g = <l|g> h for g in S_A
            IA = R.I[k]; lam = np.array([np.vdot(l, R.V[:, a]) for a in IA])
            errT1 = max(np.linalg.norm(R.E @ R.V[:, a] - lam[i] * h) for i, a in enumerate(IA))
            print("  %s: A = ctx%d, (T1) err %.1e, ||h||^2 = %.6f, max| |lam|^2 - (1-9c) | = %.1e, sum s lam = %.1e" % (
                R.name, k, errT1, np.linalg.norm(h) ** 2, np.abs(np.abs(lam) ** 2 - (1 - 9 * R.c[IA])).max(), abs(s[IA] @ lam)))
            for X in range(3):
                if X == k: continue
                IX = R.I[X]; nu = np.vdot(l, R.Pi[X] @ l).real
                M = R.Pi[k] @ R.Pi[X] @ R.Pi[k]; L = np.outer(l, l.conj())
                errT2 = np.linalg.norm(M - (R.P + 0.25 * (R.Pi[k] - R.P - L) + nu * L))
                errT3 = np.linalg.norm(R.Pi[X] @ (2 * h - l))
                v = 2 * R.Pi[X] @ h; phi = np.array([np.vdot(v, R.V[:, x]) for x in IX])
                # edge formula, row and column formulas
                e_edge = max(abs(G[a, x] - (3 * s[a] * s[x] + np.conj(lam[i]) * phi[j]))
                             for i, a in enumerate(IA) for j, x in enumerate(IX) if adj[a, x])
                e_row = 0; e_col = 0; fXmax = 0; fAmax = 0
                for i, a in enumerate(IA):
                    N = [j for j, x in enumerate(IX) if adj[a, x]]; out = [j for j in range(len(IX)) if j not in N]
                    f = R.c[IX][N].sum(); fXmax = max(fXmax, f)
                    e_row = max(e_row, abs(3 * R.c[a] * (1 - 3 * f) - abs(lam[i]) ** 2 * (np.abs(phi[out]) ** 2).sum()))
                for j, x in enumerate(IX):
                    N = [i for i, a in enumerate(IA) if adj[a, x]]
                    f = R.c[IA][N].sum(); fAmax = max(fAmax, f)
                    e_col = max(e_col, abs(3 * R.c[x] * (1 - 3 * f) - abs(phi[j]) ** 2 * (1 - (np.abs(lam[N]) ** 2).sum())))
                # D_X graph and the edge identity (3/4) s s' + (nu - 1/4) conj(lam) lam' = 0
                DX = [(i, i2) for i, i2 in itertools.combinations(range(10), 2)
                      if not any(adj[IA[i], x] and adj[IA[i2], x] for x in IX)]
                e_D = max([abs(0.75 * s[IA[i]] * s[IA[i2]] + (nu - 0.25) * np.conj(lam[i]) * lam[i2]) for i, i2 in DX] + [0])
                # components of D_X
                comp = list(range(10))
                def find(a):
                    while comp[a] != a: a = comp[a]
                    return a
                for i, i2 in DX: comp[find(i)] = find(i2)
                ncomp = len(set(find(i) for i in range(10)))
                degA = max(adj[x, IA].sum() for x in IX); degX = max(adj[a, IX].sum() for a in IA)
                print("     X = ctx%d (|X| = %d): nu = %.6f, (T2) err %.1e, (T3) err %.1e | edge %.1e row %.1e col %.1e |"
                      " max f_X(a) = %.4f, max f_A(x) = %.4f, max|N_A(x)| = %d, max|N_X(a)| = %d, D_X: %d edges, %d components, edge-identity err %.1e" % (
                          X, len(IX), nu, errT2, errT3, e_edge, e_row, e_col, fXmax, fAmax, degA, degX, len(DX), ncomp, e_D))


def rand_unit(n, cplx=True):
    z = rng.normal(size=n) + (1j * rng.normal(size=n) if cplx else 0); return z / np.linalg.norm(z)


def model(tail, d_tail=3):
    """build psi (+) 8 trines (+) tail in C^(1+16+d_tail); tail = list of three projectors on C^d_tail.
    Trine plane j: u = (sqrt3/2) p + m/2 (ctx 0), v = (sqrt3/2) p - m/2 (ctx 1), m (ctx 2)."""
    D = 1 + 16 + d_tail
    P = np.zeros((D, D), complex); P[0, 0] = 1
    Pis = [P.copy() for _ in range(3)]
    for j in range(8):
        p = np.zeros(D, complex); m = np.zeros(D, complex); p[1 + 2 * j] = 1; m[2 + 2 * j] = 1
        u = np.sqrt(3) / 2 * p + m / 2; v = np.sqrt(3) / 2 * p - m / 2
        for t, w in enumerate([u, v, m]): Pis[t] += np.outer(w, w.conj())
    for t in range(3):
        Pis[t][17:, 17:] += tail[t]
    return P, Pis


def blocks_of(Pk, Pl, P):
    """principal-angle data of (Pk - P, Pl - P): number of blocks (0 < kappa < 1), cap dim, sector dims."""
    Ak, Al = Pk - P, Pl - P
    wk, Vk = np.linalg.eigh(Ak); Uk = Vk[:, wk > 0.5]; wl, Vl = np.linalg.eigh(Al); Ul = Vl[:, wl > 0.5]
    kap = np.linalg.svd(Uk.conj().T @ Ul, compute_uv=False)
    nb = int(((kap > 1e-9) & (kap < 1 - 1e-9)).sum()); ncap = int((kap >= 1 - 1e-9).sum())
    return nb, ncap, Uk.shape[1] - nb - ncap, Ul.shape[1] - nb - ncap, kap


def part2():
    print("PART 2a: (10,11,11) model psi + 8 trines + tail (q = e1, B_T = <e1,e2>, C_T = <e1,c>, A_T = <l>), random complex data")
    e1, e2, e3 = np.eye(3, dtype=complex)
    worst = dict(T1=0, T2=0, T3eq=0, BC=0, CB=0, trace=0)
    counts = []
    for trial in range(400):
        mode = trial % 4
        g = rng.uniform(0, 1) if mode != 1 else 0.0
        hh = np.sqrt(1 - g * g)
        c = g * e2 + hh * e3
        # choose l satisfying |x1|^2 + g conj(x2) z = 0, z = <c|l> = g x2 + hh x3
        if mode == 0:      # generic (i-gen): pick x1, x2 then solve for x3
            x1 = rng.normal() + 1j * rng.normal(); x2 = rng.normal() + 1j * rng.normal()
            z = -abs(x1) ** 2 / (g * np.conj(x2)); x3 = (z - g * x2) / hh
        elif mode == 1:    # g = 0  ->  x1 = 0
            x1 = 0; x2 = rng.normal() + 1j * rng.normal(); x3 = rng.normal() + 1j * rng.normal()
        elif mode == 2:    # x1 = 0, z = 0
            x1 = 0; x2 = rng.normal() + 1j * rng.normal(); x3 = -g * x2 / hh
        else:              # x1 = 0, x2 = 0
            x1 = 0; x2 = 0; x3 = 1.0
        l = x1 * e1 + x2 * e2 + x3 * e3; nl = np.linalg.norm(l); l = l / nl
        x1, x2, x3 = l; z = np.vdot(c, l)
        AT = np.outer(l, l.conj()); BT = np.outer(e1, e1) + np.outer(e2, e2); CT = np.outer(e1, e1) + np.outer(c, c.conj())
        worst['trace'] = max(worst['trace'], abs(np.trace(AT @ BT @ CT)))
        worst['BC'] = max(worst['BC'], np.linalg.norm(BT @ CT @ l - (x1 * e1 + g * z * e2)))
        worst['CB'] = max(worst['CB'], np.linalg.norm(CT @ BT @ l - (x1 * e1 + g * x2 * c)))
        P, Pis = model([AT, BT, CT])
        D = P.shape[0]; E = sum(Pis) - 1.5 * np.eye(D) - 1.5 * P
        A = Pis[0]; lfull = np.zeros(D, complex); lfull[17:] = l
        h = E @ lfull
        wA, VA = np.linalg.eigh(A); SA = VA[:, wA > 0.5]
        worst['T1'] = max(worst['T1'], np.linalg.norm(E @ SA - np.outer(h, lfull.conj()) @ SA))
        tr = np.trace((Pis[0] - P) @ (Pis[1] - P) @ (Pis[2] - P))
        for X in (1, 2):
            Y = 3 - X
            nu = np.vdot(lfull, Pis[X] @ lfull).real
            L = np.outer(lfull, lfull.conj())
            worst['T2'] = max(worst['T2'], np.linalg.norm(A @ Pis[X] @ A - (P + 0.25 * (A - P - L) + nu * L)))
            T3 = np.linalg.norm(Pis[X] @ (2 * h - lfull))
            XY = np.linalg.norm(Pis[X][17:, 17:] @ Pis[Y][17:, 17:] @ l)
            worst['T3eq'] = max(worst['T3eq'], abs(T3 - 2 * XY))
        nAB = blocks_of(Pis[0], Pis[1], P); nAC = blocks_of(Pis[0], Pis[2], P); nBC = blocks_of(Pis[1], Pis[2], P)
        counts.append((mode, abs(x1) > 1e-9, nAB[:4], nAC[:4], nBC[:4], abs(tr + 1) < 1e-9))
    print("   worst errors:", {k: "%.1e" % v for k, v in worst.items()},
          "(T3eq = | ||Pi_X(2h-l)|| - 2||X_T Y_T l|| |)")
    names = {0: "i-gen (x1 != 0)", 1: "g = 0", 2: "x1 = z = 0", 3: "x1 = x2 = 0"}
    for mode in range(4):
        rows = [r for r in counts if r[0] == mode]
        kinds = sorted(set((r[2], r[3], r[4], r[5]) for r in rows))
        print("   %-16s: (blocks, cap, secA, secB) of (A,B), (A,C), (B,C); tr(A'B'C') = -1:" % names[mode])
        for kd in kinds: print("        ", kd, " x%d" % sum(1 for r in rows if (r[2], r[3], r[4], r[5]) == kd))


def part3():
    print("PART 3: (10,10,11) model: A1_T = <l1>, A2_T = <l2>, C_T plane in C^3 with <l1|l2><l2|C_T l1> = 0;"
          " (10,10,10): three lines with zero triple product")
    worst = 0; worst2 = 0; worst3 = 0
    for trial in range(300):
        CT_basis = np.linalg.qr(rng.normal(size=(3, 2)) + 1j * rng.normal(size=(3, 2)))[0]
        CT = CT_basis @ CT_basis.conj().T
        l1 = rand_unit(3)
        if trial % 2 == 0:   # l1 perp l2
            w = rand_unit(3); l2 = w - l1 * np.vdot(l1, w); l2 /= np.linalg.norm(l2); Xc = 2   # X = C
        else:                # <l2|C_T l1> = 0
            w = rand_unit(3); y = CT @ l1; l2 = w - y * np.vdot(y, w) / np.vdot(y, y); l2 /= np.linalg.norm(l2); Xc = 1   # X = A2
        tail = [np.outer(l1, l1.conj()), np.outer(l2, l2.conj()), CT]
        P, Pis = model(tail)
        D = P.shape[0]; E = sum(Pis) - 1.5 * np.eye(D) - 1.5 * P
        lf = np.zeros(D, complex); lf[17:] = l1; h = E @ lf
        worst = max(worst, np.linalg.norm(Pis[Xc] @ (2 * h - lf)))
        worst2 = max(worst2, abs(np.trace((Pis[0] - P) @ (Pis[1] - P) @ (Pis[2] - P)) + 1))
    for trial in range(300):  # (10,10,10): three lines, l1 perp l2 (k = third index = 2)
        l1 = rand_unit(3); w = rand_unit(3); l2 = w - l1 * np.vdot(l1, w); l2 /= np.linalg.norm(l2); l3 = rand_unit(3)
        tail = [np.outer(t, t.conj()) for t in (l1, l2, l3)]
        P, Pis = model(tail); D = P.shape[0]; E = sum(Pis) - 1.5 * np.eye(D) - 1.5 * P
        lf = np.zeros(D, complex); lf[17:] = l1; h = E @ lf      # A = A_1 (i = 0), X = A_3 (k = 2)
        worst3 = max(worst3, np.linalg.norm(Pis[2] @ (2 * h - lf)))
    print("   (10,10,11): max ||Pi_X(2h - l1)|| over 300 tails = %.1e, max |tr(A1'A2'C') + 1| = %.1e" % (worst, worst2))
    print("   (10,10,10): max ||Pi_{A_k}(2h - l_i)|| over 300 tails = %.1e" % worst3)


if __name__ == "__main__":
    part1(); part2(); part3()
