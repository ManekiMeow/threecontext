"""round6/seven2 checks.
Part 1 (all test realizations of round3/verify-d20/rlz.py, every ordered pair of contexts X, Y):
  row identity 3c_x(1-3f) = D_x + 4 sum_{y !~ x}|<g_y|E g_x>|^2, D_x = 2Re<g_x|Pi_Y E|g_x> - 4||Pi_Y E g_x||^2,
  D_x <= c_x(6 - 4/(1-f)), P := -sum_x D_x = -sum_y D_y = 4tr(Pi_X E Pi_Y E) - 2Re tr(Pi_X Pi_Y E),
  sum_x c_x/(1-f_Y(x)) <= 3/2 + P/4, 9M = 3 + P - 4 sum_{x!~y}|<g_x|E g_y>|^2, 1/tr(Pi_X Pi_Y) <= M <= (2+P)/(6+P).
Part 2 (synthetic seven-plane models of round5/seven/synth_bc.py, x = 10, 11, 12, real/complex/wide):
  E g = lam l + (P_b' - 1/2)P_C' g on S_C, column defect closed form, P_AB, P_AC, P_BC closed forms, (T2) for (B,C),
  Gram identities of the (10,10,10) shape space in d = 19."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round5/seven')
import numpy as np
import rlz, synth_bc

def P_of(PX, PY, E):
    return (4 * np.trace(PX @ E @ PY @ E) - 2 * np.trace(PX @ PY @ E)).real

Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
e_row = e_sym = e_M = 0.0; min_sl_ev = min_sl_bud = min_sl_M = min_sl_low = 1e9; npairs = nev = 0
for R in Rs:
    G = R.V.conj().T @ R.V; E = R.E; s = np.sqrt(R.c)
    for X in range(3):
        for Y in range(3):
            if X == Y: continue
            PX, PY = R.Pi[X], R.Pi[Y]
            D = {}; bud = 0.0; S = 0.0; M = 0.0
            for x in R.I[X]:
                g = R.V[:, x]; PEg = PY @ E @ g
                D[x] = 2 * np.vdot(g, PEg).real - 4 * np.vdot(PEg, PEg).real
                N = [y for y in R.I[Y] if abs(G[x, y]) > 1e-9]; non = [y for y in R.I[Y] if abs(G[x, y]) <= 1e-9]
                f = R.c[N].sum(); ex = R.V[:, non].conj().T @ (E @ g)
                e_row = max(e_row, abs(3 * R.c[x] * (1 - 3 * f) - D[x] - 4 * np.sum(np.abs(ex) ** 2)))
                S += np.sum(np.abs(ex) ** 2); M += R.c[x] * f
                if R.c[x] > 1e-12:
                    min_sl_ev = min(min_sl_ev, R.c[x] * (6 - 4 / (1 - f)) - D[x]); bud += R.c[x] / (1 - f); nev += 1
            P1 = -sum(D.values())
            P2 = 0.0
            for y in R.I[Y]:
                g = R.V[:, y]; PEg = PX @ E @ g
                P2 -= 2 * np.vdot(g, PEg).real - 4 * np.vdot(PEg, PEg).real
            P3 = P_of(PX, PY, E)
            e_sym = max(e_sym, abs(P1 - P2), abs(P1 - P3))
            # here M = sum_x c_x f_Y(x) and S = sum over x of non-neighbour terms with E acting on g_x: 9M = 3 + P - 4S
            e_M = max(e_M, abs(9 * M - 3 - P1 + 4 * S))
            min_sl_bud = min(min_sl_bud, 1.5 + P1 / 4 - bud)
            min_sl_M = min(min_sl_M, (2 + P1) / (6 + P1) - M)
            min_sl_low = min(min_sl_low, M - 1 / np.trace(PX @ PY).real)
            npairs += 1
print("PART 1: %d realizations, %d ordered pairs, %d positive events" % (len(Rs), npairs, nev))
print("  row identity err %.1e | P symmetry/trace err %.1e | 9M identity err %.1e" % (e_row, e_sym, e_M))
print("  min slack: per-event bound %.3e | budget (*) %.3e | M <= (2+P)/(6+P) %.3e | M >= 1/tr %.3e" % (min_sl_ev, min_sl_bud, min_sl_M, min_sl_low))

rng = np.random.default_rng(11)
err = dict(Eg=0, col=0, PAB=0, PAC=0, PBC=0, T2=0, S2=0, gram1=0, gram2=0); cnt = 0
for x in (10, 11, 12):
    for real in (False, True):
        for wide in (False, True):
            for rep in range(5):
                M = synth_bc.build(x, rng, real=real, wide=wide)
                d = M['d']; I = np.eye(d); PA, PB, PC, P = M['PA'], M['PB'], M['PC'], M['P']
                E = PA + PB + PC - 1.5 * I - 1.5 * P
                l, lp, al = M['l'], M['lperp'], M['alpha']; a = al ** 2
                bp = M['bp']; ov = np.vdot(bp, lp); bp = bp * ov / abs(ov)      # rephase: beta = <b'|l_perp> > 0
                beta = np.vdot(bp, lp).real; tau = 3 * a / (8 * beta); gam = beta + 2 * tau
                PCp = sum(np.outer(v, v.conj()) for v in M['Cp'])
                nu = np.vdot(PCp @ bp, PCp @ bp).real; nuB = 0.75 * a + beta ** 2
                nuC = 0.75 * a + np.vdot(PCp @ lp, PCp @ lp).real
                err['S2'] = max(err['S2'], abs(np.vdot(bp, PCp @ lp) + tau))
                Pb = np.outer(bp, bp.conj())
                for _ in range(5):
                    g = synth_bc.rand_in(M['SC'], rng)
                    lam = np.vdot(l, g); th = np.vdot(lp, PCp @ g); eta = np.vdot(bp, g)
                    err['Eg'] = max(err['Eg'], np.linalg.norm(E @ g - lam * l - (Pb - 0.5 * I) @ (PCp @ g)))
                    PEg = PB @ E @ g; Dg = 2 * np.vdot(g, PEg).real - 4 * np.vdot(PEg, PEg).real
                    cf = (1 - 4 * nuB) * abs(lam) ** 2 - (np.conj(lam) * (th + 2 * beta * eta)).real
                    err['col'] = max(err['col'], abs(Dg - cf))
                err['PAB'] = max(err['PAB'], abs(P_of(PA, PB, E) - (gam ** 2 - nuB)))
                err['PAC'] = max(err['PAC'], abs(P_of(PA, PC, E) - (0.75 * a + 4 * beta ** 2 * nu)))
                err['PBC'] = max(err['PBC'], abs(P_of(PB, PC, E) - (4 * nuB * nuC - 1.5 * a)))
                T2 = P + 0.25 * (PB - P - Pb) + nu * Pb
                err['T2'] = max(err['T2'], np.abs(PB @ PC @ PB - T2).max())
                if x == 10 and not wide:
                    cp = M['Cp'][0]; bC = abs(np.vdot(cp, lp))
                    err['gram1'] = max(err['gram1'], abs(beta * bC * np.sqrt(nu) - 3 * a / 8))
                    err['gram2'] = max(err['gram2'], abs((1 - nu) * (1 - a) - beta ** 2 - bC ** 2 - 0.75 * a))
                cnt += 1
print("PART 2: %d synthetic models (x = 10, 11, 12; real/complex; d minimal and wide)" % cnt)
print("  " + "  ".join("%s %.1e" % (k, v) for k, v in err.items()))
