"""Checks of entry 4 (BC1)-(BC4) and entry 6 (row defect formula) on synthetic seven-plane configurations
(synth_bc.py; complex generic tails, x = |C| in {10,11,12}, minimal and widened tails, real and complex)."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from synth_bc import build, rand_in, proj
rng = np.random.default_rng(11)
worst = {}
def rec(k, v):
    worst[k] = max(worst.get(k, 0.0), float(v))
ncfg = 0
for x in (10, 11, 12):
    for wide in (False, True):
        for real in (False, True):
            for rep in range(5):
                M = build(x, rng, real=real, wide=wide); ncfg += 1
                PA, PB, PC, P = M['PA'], M['PB'], M['PC'], M['P']
                d = M['d']; I = np.eye(d)
                E = PA + PB + PC - 1.5 * I - 1.5 * P
                l, lperp, alpha, yN, zN = M['l'], M['lperp'], M['alpha'], M['yN'], M['zN']
                bp = M['bp']; ph = np.vdot(bp, lperp); bp = bp * ph / abs(ph)     # beta = <b'|l_perp> > 0
                beta = np.vdot(bp, lperp).real
                Cp = M['Cp']; PCp = proj(Cp)
                rec('triple tr(PA PB PC)', abs(np.trace(PA @ PB @ PC)))
                VA = np.column_stack(M['SA']); rec('rank E|S_A - 1', abs(int((np.linalg.svd(E @ VA, compute_uv=False) > 1e-9).sum()) - 1))
                rec('|El|^2 - 1/4', abs(np.linalg.norm(E @ l) ** 2 - 0.25))
                # (S2) triple constraint and S6 form
                rec('S6 <b|P_C l_perp> = -(3/8)a^2/beta', abs(np.vdot(bp, PCp @ lperp) + 0.375 * alpha ** 2 / beta))
                # (BC1)
                nuBC = np.linalg.norm(PCp @ bp) ** 2
                rhs = P + (PB - P - np.outer(bp, bp.conj())) / 4 + nuBC * np.outer(bp, bp.conj())
                rec('BC1 PB PC PB', np.abs(PB @ PC @ PB - rhs).max())
                rec('nu_BC < 1 margin (want >0)', 0)  # placeholder
                worst.setdefault('min 1 - nu_BC', 1.0); worst['min 1 - nu_BC'] = min(worst['min 1 - nu_BC'], 1 - nuBC)
                # (BC2) for |C| = 10
                if x == 10:
                    cp = Cp[0]
                    rhs2 = P + (PC - P - np.outer(cp, cp.conj())) / 4 + abs(np.vdot(bp, cp)) ** 2 * np.outer(cp, cp.conj())
                    rec('BC2 PC PB PC (|C|=10)', np.abs(PC @ PB @ PC - rhs2).max())
                else:
                    w = PCp @ bp
                    rhs3 = P + (PC - P - PCp) / 4 + np.outer(w, w.conj())
                    rec('BC2gen PC PB PC (|C|>10)', np.abs(PC @ PB @ PC - rhs3).max())
                # principal cosines of (B', C')
                VB = np.column_stack(M['SB'][1:]); VC = np.column_stack(M['SC'][1:])
                sv = np.sort(np.linalg.svd(VB.conj().T @ VC, compute_uv=False))
                half = np.sum(np.abs(sv - 0.5) < 1e-9)
                rec('#cos=1/2 in (B,C) != 8', abs(half - 8))
                other = sv[np.abs(sv - 0.5) > 1e-9]
                rec('9th cosine - ||P_C b\'||', abs(np.max(other) - np.sqrt(nuBC)) if len(other) else 1)
                # (BC4)/(S7): E g = lam l + y e_C on S_B; <e_C|g_c> = <b'|g_c>/2 on S_C
                eC = PCp @ bp - bp / 2
                for _ in range(3):
                    g = rand_in(M['SB'], rng); lam = np.vdot(l, g); y = np.vdot(bp, g)
                    rec('E g = lam l + y e_C (g in S_B)', np.abs(E @ g - lam * l - y * eC).max())
                    gc = rand_in(M['SC'], rng)
                    rec('<e_C|g_c> = <b\'|g_c>/2', abs(np.vdot(eC, gc) - np.vdot(bp, gc) / 2))
                    # B-C edge formula part: 2<E g|g_c> = 2 conj(lam) <l|g_c> + conj(y) <b'|g_c>
                    rec('2<Eg|g_c> formula', abs(2 * np.vdot(E @ g, gc) - (2 * np.conj(lam) * np.vdot(l, gc) + np.conj(y) * np.vdot(bp, gc))))
                    # entry 6: row defect Delta(g) = 2<g|PC E|g> - 4||PC E g||^2
                    nuC = np.linalg.norm(PC @ l) ** 2
                    gam = beta + 0.75 * alpha ** 2 / beta
                    Dl = 2 * np.vdot(g, PC @ E @ g) - 4 * np.linalg.norm(PC @ E @ g) ** 2
                    form = (1 - 4 * nuC) * abs(lam) ** 2 - gam * np.conj(y) * lam + 1.5 * alpha ** 2 / beta * (np.conj(y) * lam).real
                    rec('Delta(g) formula', abs(Dl - form))
                    # real-tail version: if conj(y) lam real, Delta = (1-4nuC)|lam|^2 - (beta - 3a^2/(4beta)) conj(y) lam
                    # test on g with real tail coordinates (x_b, y_b) real up to a common phase
                    xr, yr = rng.normal(size=2); th = rng.uniform(0, 2 * np.pi)
                    others = [v for v in M['SB'] if not (np.allclose(v, yN) or np.allclose(v, M['bp']))]
                    gr = np.exp(1j * th) * (xr * yN + yr * bp) + sum((rng.normal() + 1j * rng.normal()) * v for v in others)
                    gr = gr / np.linalg.norm(gr)
                    lam2 = np.vdot(l, gr); y2 = np.vdot(bp, gr)
                    rec('reality: Im(conj(y)lam) for real tail', abs((np.conj(y2) * lam2).imag))
                    Dl2 = 2 * np.vdot(gr, PC @ E @ gr) - 4 * np.linalg.norm(PC @ E @ gr) ** 2
                    form2 = (1 - 4 * nuC) * abs(lam2) ** 2 - (beta - 0.75 * alpha ** 2 / beta) * (np.conj(y2) * lam2).real
                    rec('Delta real-tail formula', abs(Dl2 - form2))
                    rec('Im Delta for real tail', abs(Dl2.imag))
                    # general-rank row identity premise: 3c(1-3f) = Delta + 4 sum_{c not in N}|<g_c|Eg>|^2 is event-level (not testable here)
print("configurations:", ncfg)
for k, v in worst.items():
    print("%-45s %.3e" % (k, v))
