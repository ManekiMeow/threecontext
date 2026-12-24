"""Checks of the rank-one identities (R1)-(R5) of NOTES.md entry 1 and of the general-rank triple-product identity.
Run: OMP_NUM_THREADS=1 python3 check_rank1.py"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases

def orth(M, tol=1e-9):
    if M.shape[1] == 0: return M
    u, s, vh = np.linalg.svd(M, full_matrices=False); return u[:, s > tol]

def null_in(Q, M, tol=1e-9):
    """ONB of {Q x : M Q x = 0} (Q has orthonormal columns)."""
    if Q.shape[1] == 0: return Q
    u, s, vh = np.linalg.svd(M @ Q); r = int((s > tol).sum())
    return Q @ vh[r:].conj().T

def run(R):
    R = fix_phases(R); out = []
    G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-9
    for k in range(3):
        A = R.I[k]
        if len(A) != 10: continue
        # skip zero-probability events
        if R.c[A].min() < 1e-12: out.append((R.name, k, 'has c=0 event, skipped')); continue
        X, W = [j for j in range(3) if j != k]
        PA, PX, PW, E, P, psi = R.Pi[k], R.Pi[X], R.Pi[W], R.E, R.P, R.psi
        Om = 4 * E @ PA @ E; ev = np.linalg.eigvalsh((Om + Om.conj().T) / 2); r = int((ev > 1e-9).sum())
        VA = R.V[:, A]                       # ONB of S_A
        Ap = orth(VA - np.outer(psi, psi.conj() @ VA))  # A' (dim 9)
        U = null_in(Ap, E)                   # ker E cap A'
        L = orth(Ap - U @ (U.conj().T @ Ap)) # A' - U
        # general-rank triple product: tr(P_L Pi_X Pi_W) = (1-r)/8
        trL = np.trace(L.conj().T @ PX @ PW @ L)
        e_trip = abs(trL - (1 - r) / 8)
        # (R1) on U
        e_R1 = np.abs((PX + PW) @ U - U / 2).max() if U.shape[1] else 0
        # number of common trine planes: U0 = {u in U: Pi_A (Pi_X - Pi_W) u = 0}
        U0 = null_in(U, PA @ (PX - PW))
        rec = dict(name=R.name, ctx=k, sizes=tuple(len(I) for I in R.I), r=r, dimU=U.shape[1], dimU0=U0.shape[1],
                   e_trip=e_trip, e_R1=e_R1)
        if r == 1:
            l = L[:, 0]; h = E @ l
            lam = l.conj() @ VA  # lam_a = <l|g_a>
            rec['e_T1'] = np.abs(E @ VA - np.outer(h, lam)).max()
            rec['e_h'] = abs(np.linalg.norm(h) ** 2 - 0.25)
            rec['e_lam'] = np.abs(np.abs(lam) ** 2 - (1 - 9 * R.c[A])).max()
            rec['e_R2'] = abs(l.conj() @ PX @ PW @ l)
            PU = U @ U.conj().T
            errs = []
            for (Xc, Wc) in [(X, W), (W, X)]:
                PXc, PWc = R.Pi[Xc], R.Pi[Wc]
                kap = PU @ (PXc - PWc) @ l
                nu = np.linalg.norm(PXc @ l) ** 2
                e1 = np.abs(PU @ PXc @ l - kap / 2).max()
                M = PA @ PXc @ PA; Mf = P + PU / 4 + nu * np.outer(l, l.conj()) + (np.outer(kap, l.conj()) + np.outer(l, kap.conj())) / 2
                e2 = np.abs(M - Mf).max()
                v1 = PXc @ l; v2 = 2 * PXc @ h
                e3 = np.abs(PU @ v2 - kap).max(); e4 = abs(l.conj() @ v2 - nu)
                e5 = abs(v1.conj() @ (v2 - v1))     # w_X perp v1
                XI = R.I[Xc]; phi = v2.conj() @ R.V[:, XI]
                s = np.sqrt(R.c)
                # edge formula
                e6 = 0
                for i, a in enumerate(A):
                    for j, x in enumerate(XI):
                        if adj[a, x]:
                            e6 = max(e6, abs(G[a, x] - (3 * s[a] * s[x] + np.conj(lam[i]) * phi[j])))
                # row formula
                e7 = 0
                for i, a in enumerate(A):
                    N = [j for j, x in enumerate(XI) if adj[a, x]]
                    f = R.c[XI[N]].sum()
                    lhs = 3 * R.c[a] * (1 - 3 * f)
                    rhs = abs(lam[i]) ** 2 * (nu - (np.abs(phi[N]) ** 2).sum()) + lam[i] * (R.V[:, a].conj() @ kap)
                    e7 = max(e7, abs(lhs - rhs))
                # column formula
                e8 = 0
                for j, x in enumerate(XI):
                    N = [i for i, a in enumerate(A) if adj[a, x]]
                    f = R.c[A[N]].sum()
                    lhs = 3 * R.c[x] * (1 - 3 * f)
                    gx = R.V[:, x]
                    rhs = (v2.conj() @ gx) * (gx.conj() @ v1) - abs(phi[j]) ** 2 * (np.abs(lam[N]) ** 2).sum()
                    e8 = max(e8, abs(lhs - rhs))
                errs.append(dict(X=Xc, nu=nu, kap=np.linalg.norm(kap), e_kap=e1, e_gram=e2, e_v2U=e3, e_v2l=e4,
                                 e_wperp=e5, e_edge=e6, e_row=e7, e_col=e8, w=np.linalg.norm(v2 - v1)))
            rec['X'] = errs
        out.append(rec)
    return out

if __name__ == "__main__":
    Rs = base_realizations() + extra_realizations() + split_realizations()
    for R in Rs:
        for rec in run(R):
            if isinstance(rec, tuple): print(rec); continue
            print("%-45s ctx%d %s r=%d dimU=%d dimU0=%d  trip %.1e  R1 %.1e" % (rec['name'][:45], rec['ctx'], rec['sizes'],
                  rec['r'], rec['dimU'], rec['dimU0'], rec['e_trip'], rec['e_R1']))
            if rec['r'] == 1:
                print("    T1 %.1e  |h|^2 %.1e  lam %.1e  R2 %.1e" % (rec['e_T1'], rec['e_h'], rec['e_lam'], rec['e_R2']))
                for e in rec['X']:
                    print("    X=ctx%d nu=%.4f |kap|=%.2e |w|=%.3f errs: kap %.1e gram %.1e v2U %.1e v2l %.1e wperp %.1e edge %.1e row %.1e col %.1e" % (
                        e['X'], e['nu'], e['kap'], e['w'], e['e_kap'], e['e_gram'], e['e_v2U'], e['e_v2l'], e['e_wperp'], e['e_edge'], e['e_row'], e['e_col']))
