"""Referee check of the event-level identities (general forms) on the rlz.py test realizations, written independently
of the attack scripts.  For every 10-event context A with all c > 0 and rank-one Omega (r = 1), with eight common trine
planes (n_t = 8 is tested), and every other context X with all c > 0:
  edge formula G_ax = 3 s_a s_x + conj(lam_a) phi_x on edges (Prop 3.75(b));
  COL (general): c_x(n_x - 3 - U_x) + (1 - U_x)|phi_x|^2 = Re(conj(phi_x) <w|g_x>),  w = v2 - v1  (kappa B Phi in H8);
  ROW: c_a(m_a - 3 - U^X_a) = u_a(sum_{N_X(a)} |phi|^2 - nu_X)        (kappa_X = 0 case of Prop 3.75(c));
  DEGPHI: Lambda_N (s_x, phi_x) = (3 s_x, <l|g_x>), D_x := <l|g_x> - U_x phi_x, c_x(n_x-3-U_x) = -Re(conj(phi_x) D_x),
          |D_x|^2 <= c_x(n_x - U_x)U_x, |D_x|^2 <= c_x(9 - n_x + U_x)(1 - U_x);
  KER rows: for unit q in S_X cap S_A^perp:  sum_{x in N_X(a)} (3 s_a s_x + conj(lam_a) phi_x) conj(<q|g_x>) = 0;
            sum_{x in N_X(a)} (3 s_a s_x + conj(lam_a) phi_x) conj(<v1|g_x>) = nu_X conj(lam_a)   (= sqrt(nu) * 2nd row);
  LOC (general): Re sum_{x in N} conj(phi_x)<w|g_x> = 9 sum_{a' != a} c_a' c(N cap N_X(a')) - (2 + u_a) f_X(a)
                 + sum_{x in N} (1 - U_x)|phi_x|^2;
  PHASE(a): a != a' with disjoint X-neighbourhoods: (3/4)s s' + (nu - 1/4) conj(lam) lam' = 0;
  PHASE(b) general (= EP-YGRAM general entry): x != x' with disjoint A-neighbourhoods: <g_x|Pi_A|g_x'> = 0 and
           (3/4)s s' - <g_x|P_{X_R}|g_x'>/4 + <g_x|l><l|g_x'> = 0;
  PHASE(c): y in X, z in the third context W, y !~ z, N_A(y) cap N_A(z) empty:
           <g_y|E|g_z> = -(3/2)s_y s_z and = conj(<l|g_y>)<l|g_z> + <P_R g_y|P_R g_z>/2.
Run: OMP_NUM_THREADS=1 python3 ref_events.py"""
import os, sys, warnings
warnings.filterwarnings("ignore")
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases

def orth(M, tol=1e-9):
    if M.shape[1] == 0: return M
    u, s, vh = np.linalg.svd(M, full_matrices=False); return u[:, s > tol]

worst = {}; cnt = {}
def rec(k, v):
    worst[k] = max(worst.get(k, -np.inf), float(v)); cnt[k] = cnt.get(k, 0) + 1
minslack = np.inf; ncases = 0; names = []
for R in base_realizations() + extra_realizations() + split_realizations():
    R = fix_phases(R); G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-9; np.fill_diagonal(adj, False)
    c = R.c; s = np.sqrt(np.maximum(c, 0)); uu = 1 - 9 * c; psi = R.psi; E = R.E; D = R.D
    for k in range(3):
        A = list(R.I[k])
        if len(A) != 10 or c[A].min() < 1e-12: continue
        VA = R.V[:, A]
        # E restricted to S_A: rank?
        sv = np.linalg.svd(E @ VA, compute_uv=False)
        if (sv > 1e-8).sum() != 1: continue
        _, _, vh = np.linalg.svd(E @ VA); l = VA @ vh[0].conj(); l = l - psi * (psi.conj() @ l); l /= np.linalg.norm(l)
        h = E @ l
        lam = l.conj() @ VA
        # common trine planes: U = A' minus l ; p_u = (Pi_X - Pi_W) u ; U_0 = {u : Pi_A p_u = 0}
        others = [j for j in range(3) if j != k]
        Ap = orth(VA - np.outer(psi, psi.conj() @ VA)); Usp = orth(Ap - np.outer(l, l.conj() @ Ap))
        X0, W0 = others
        pU = (R.Pi[X0] - R.Pi[W0]) @ Usp
        nt = Usp.shape[1] - np.linalg.matrix_rank(R.Pi[k] @ pU, tol=1e-8)
        if nt != 8: continue
        T = orth(np.column_stack([Usp, pU])); PT = T @ T.conj().T
        PRr = np.eye(D) - R.P - PT                      # projector onto R
        rec('R reduces Pi_A, Pi_X, Pi_W', max(np.abs(PRr @ R.Pi[j] - R.Pi[j] @ PRr).max() for j in range(3)))
        rec('Pi_A on R = l l^*', np.abs(PRr @ R.Pi[k] @ PRr - np.outer(l, l.conj())).max())
        names.append(R.name)
        for X in others:
            Y = list(R.I[X]); Wc = [j for j in range(3) if j not in (k, X)][0]; Z = list(R.I[Wc])
            if c[Y].min() < 1e-12: continue
            ncases += 1
            PX = R.Pi[X]
            v1 = PX @ l; v2 = 2 * PX @ h; w = v2 - v1; nu = np.linalg.norm(v1) ** 2
            phi = v2.conj() @ R.V[:, Y]
            rec('nu in (0,1)? (records nu*(1-nu))', nu * (1 - nu))
            rec('|w| (kappa-analogue)', np.linalg.norm(w))
            NA = {y: [i for i, a in enumerate(A) if adj[a, y]] for y in Y}
            for j, y in enumerate(Y):
                gy = R.V[:, y]; N = NA[y]; n = len(N); Uy = uu[[A[i] for i in N]].sum(); f = c[[A[i] for i in N]].sum()
                for i in N:
                    rec('edge formula', abs(G[A[i], y] - (3 * s[A[i]] * s[y] + np.conj(lam[i]) * phi[j])))
                ly = l.conj() @ gy
                col = c[y] * (n - 3 - Uy) + (1 - Uy) * abs(phi[j]) ** 2 - (np.conj(phi[j]) * (w.conj() @ gy)).real
                rec('COL general', abs(col))
                # Lambda_N
                Lam = sum(np.outer([3 * s[A[i]], lam[i]], np.conj([3 * s[A[i]], lam[i]])) for i in N)
                rec('Lambda_N (s,phi) = (3s, <l|g>)', np.abs(Lam @ np.array([s[y], phi[j]]) - np.array([3 * s[y], ly])).max())
                Dy = ly - Uy * phi[j]
                rec('DEGPHI c(n-3-U) = -Re(conj(phi) D)', abs(c[y] * (n - 3 - Uy) + (np.conj(phi[j]) * Dy).real))
                sl1 = c[y] * (n - Uy) * Uy - abs(Dy) ** 2; sl2 = c[y] * (9 - n + Uy) * (1 - Uy) - abs(Dy) ** 2
                minslack = min(minslack, sl1, sl2)
                rec('9f = n - U', abs(9 * f - (n - Uy)))
            # sector vectors of (A, X): S_X cap S_A^perp
            VY = R.V[:, Y]
            Sec = orth(VY - R.Pi[k] @ VY, 1e-9)
            # keep only directions inside S_X cap S_A^perp: null space of Pi_A restricted to S_X
            M = R.Pi[k] @ VY; _, sv2, vh2 = np.linalg.svd(M); nullity = VY.shape[1] - (sv2 > 1e-9).sum()
            qs = [VY @ vh2[-(t + 1)].conj() for t in range(nullity)]
            for i, a in enumerate(A):
                NY = [j for j, y in enumerate(Y) if adj[a, y]]; m = len(NY); UYa = uu[[Y[j] for j in NY]].sum()
                rec('ROW', abs(c[a] * (m - 3 - UYa) - uu[a] * (np.sum(np.abs(phi[NY]) ** 2) - nu)))
                Gay = np.array([3 * s[a] * s[Y[j]] + np.conj(lam[i]) * phi[j] for j in NY])
                for q in qs:
                    rec('KER row (sector q)', abs(np.sum(Gay * np.conj(q.conj() @ VY[:, NY]))))
                rec('KER 2nd row (v1)', abs(np.sum(Gay * np.conj(v1.conj() @ VY[:, NY])) - nu * np.conj(lam[i])))
                # LOC
                Nset = set(Y[j] for j in NY)
                lhs = sum((np.conj(phi[j]) * (w.conj() @ VY[:, j])).real for j in NY)
                rhs = 9 * sum(c[a2] * sum(c[y] for y in Nset if adj[a2, y]) for a2 in A if a2 != a) \
                      - (2 + uu[a]) * sum(c[y] for y in Nset) + sum((1 - uu[[A[t] for t in NA[Y[j]]]].sum()) * abs(phi[j]) ** 2 for j in NY)
                rec('LOC general', abs(lhs - rhs))
                # PHASE(a)
                for i2, a2 in enumerate(A):
                    if a2 <= a: continue
                    if not any(adj[a, y] and adj[a2, y] for y in Y):
                        rec('PHASE(a) [D_X edges]', abs(0.75 * s[a] * s[a2] + (nu - 0.25) * np.conj(lam[i]) * lam[i2]))
            # PHASE(b) general
            PXR = PX @ PRr
            for j, y in enumerate(Y):
                for j2, y2 in enumerate(Y):
                    if y2 <= y: continue
                    if not set(NA[y]) & set(NA[y2]):
                        gy, gy2 = R.V[:, y], R.V[:, y2]
                        rec('PHASE(b) <g|Pi_A|g\'> = 0 [D^A_X edges]', abs(gy.conj() @ R.Pi[k] @ gy2))
                        rec('PHASE(b) general identity', abs(0.75 * s[y] * s[y2] - (gy.conj() @ PXR @ gy2) / 4 + (gy.conj() @ l) * (l.conj() @ gy2)))
            # PHASE(c)
            for y in Y:
                for z in Z:
                    if adj[y, z]: continue
                    if any(adj[a, y] and adj[a, z] for a in A): continue
                    gy, gz = R.V[:, y], R.V[:, z]
                    val = gy.conj() @ E @ gz
                    rec('PHASE(c) <g_y|E|g_z> = -(3/2)s s', abs(val + 1.5 * s[y] * s[z]))
                    ty, tz = PRr @ gy, PRr @ gz
                    rec('PHASE(c) R-tail formula', abs(val - (np.conj(l.conj() @ gy) * (l.conj() @ gz) + (ty.conj() @ tz) / 2)))
            # Y-Z edges have disjoint A-neighbourhoods (triangle-free)
            for y in Y:
                for z in Z:
                    if adj[y, z]:
                        rec('PHASE(c) Y-Z edge has common A-nbr (must be 0)', float(any(adj[a, y] and adj[a, z] for a in A)))
print("realizations with a rank-one 10-context with eight planes:", sorted(set(names)))
print("(A, X) cases:", ncases)
for kk, v in worst.items():
    print("  %-50s %.2e   (%d instances)" % (kk, v, cnt[kk]))
print("min positivity slack of DEGPHI (must be >= -1e-12): %.2e" % minslack)
