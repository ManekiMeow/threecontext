"""Referee checks (round 4, verify-twoten) of the twoten claims on all test realizations of round3/verify-d20/rlz.py
(base 7, extra 11 incl. degenerate ones with a probability-0 event, 4 splits).  Independent re-implementation.
Usage: python3 ref_checks.py [part]   parts: split sector trine kyfan conn hall deg1 parseval merge nogo (default all)"""
import os, sys, itertools
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases, Real, check_real

TOL = 1e-8
rng = np.random.default_rng(11)


def orth(M, tol=1e-9):
    if M.shape[1] == 0: return M
    U, s, _ = np.linalg.svd(M, full_matrices=False); return U[:, s > tol * max(1, s.max())]


def perp_in(Sb, Xb, tol=1e-9):
    """orthonormal basis of span(Sb) cap span(Xb)^perp (Sb orthonormal)"""
    if Xb.shape[1] == 0 or Sb.shape[1] == 0: return Sb
    M = Xb.conj().T @ Sb
    _, s, Vh = np.linalg.svd(M); r = int((s > tol).sum()); return Sb @ Vh[r:].conj().T


def inter(Sa, Sb, tol=1e-7):
    if Sa.shape[1] == 0 or Sb.shape[1] == 0: return Sa[:, :0]
    U, s, Vh = np.linalg.svd(Sa.conj().T @ Sb); k = int((s > 1 - tol).sum()); return Sa @ U[:, :k]


def adj(R, tol=1e-9):
    G = R.V.conj().T @ R.V; A = np.abs(G) > tol; np.fill_diagonal(A, False); return A


def realizations():
    out = base_realizations() + extra_realizations() + split_realizations()
    return [fix_phases(R) for R in out]


def sv(R):
    return R.V.conj().T @ R.psi   # <g|psi>


# ---------------------------------------------------------------- SPLIT / MERGE
def split(R, u, a, b):
    V = np.vstack([R.V, np.zeros((1, R.n), dtype=complex)]); e = np.zeros(R.D + 1, dtype=complex); e[-1] = 1
    gu = V[:, u].copy(); V[:, u] = a * gu + b * e
    V = np.hstack([V, (-np.conj(b) * gu + np.conj(a) * e)[:, None]]); ctx = list(R.ctx) + [R.ctx[u]]
    return fix_phases(Real(V, ctx, R.name + " split"))


def merge(R, K):
    """Prop 3.13 contraction of the class K (same context): g = sum s_k g_k / sqrt(c(K))"""
    o = sv(R); g = sum(o[k] * R.V[:, k] for k in K); g = g / np.linalg.norm(g)
    keep = [k for k in range(R.n) if k not in K]
    V = np.hstack([R.V[:, keep], g[:, None]]); ctx = list(R.ctx[keep]) + [R.ctx[K[0]]]
    U, s, Wh = np.linalg.svd(V, full_matrices=False); k = int((s > 1e-9 * s.max()).sum())
    return fix_phases(Real(np.diag(s[:k]) @ Wh[:k], ctx, R.name + " merged"))


def rank(R):
    s = np.linalg.svd(R.V, compute_uv=False); return int((s > 1e-7 * s.max()).sum())


def validate(R):
    err, tri = check_real(R)
    G = R.V.conj().T @ R.V
    unit = np.abs(np.diag(G) - 1).max()
    l11 = max(abs(np.linalg.norm(R.E @ R.V[:, x]) ** 2 - (1 - 9 * R.c[x]) / 4) for x in range(R.n))
    sums = max(abs(R.c[I].sum() - 1) for I in R.I)
    return max(err, unit, l11, sums), tri


def part_split(Rs):
    print("== SPLIT/MERGE: split one event per context with complex a,b; validate; E spectrum; merge back")
    worst = 0; badtri = 0
    for R in Rs:
        for k in range(3):
            u = R.I[k][len(R.I[k]) // 2]
            a, b = 0.6 * np.exp(0.3j), 0.8 * np.exp(-1.2j)
            S = split(R, u, a, b)
            e1, tri = validate(S); badtri += tri
            # neighbourhoods of twins = N(u)
            A0 = adj(R); A1 = adj(S)
            nb_ok = (np.array_equal(A1[u, :R.n], A0[u]) and np.array_equal(A1[S.n - 1, :R.n], A0[u]))
            dim_ok = rank(S) == rank(R) + 1
            w0 = np.sort(np.linalg.eigvalsh(R.E)); w1 = np.sort(np.linalg.eigvalsh(S.E))
            spec = np.abs(np.sort(np.r_[w0, -0.5]) - w1).max()
            pr = abs(S.c[u] - abs(a) ** 2 * R.c[u]) + abs(S.c[S.n - 1] - abs(b) ** 2 * R.c[u])
            M = merge(S, [u, S.n - 1]); e2, tri2 = validate(M); badtri += tri2
            worst = max(worst, e1, spec, pr, e2)
            if not (nb_ok and dim_ok and rank(M) == rank(R)):
                print("   FAIL", R.name, k, nb_ok, dim_ok, rank(M), rank(R))
    print("   %d realizations x 3 contexts: max error %.1e, triangles %d" % (len(Rs), worst, badtri))


# ---------------------------------------------------------------- SECTOR
def part_sector(Rs):
    print("== SECTOR (S1)-(S3)")
    for R in Rs:
        B = [orth(R.V[:, I]) for I in R.I]; E = R.E; E2 = E @ E
        e1 = e2 = e3 = 0; s2slack = []; lines = []
        for y in range(3):
            secs = {}
            for x in range(3):
                if x == y: continue
                z = 3 - x - y
                Q = perp_in(B[y], B[x]); secs[x] = Q
                if Q.shape[1] == 0: continue
                e1 = max(e1, np.abs(E @ Q - (R.Pi[z] @ Q - Q / 2)).max(),
                         np.abs(Q.conj().T @ E2 @ Q - np.eye(Q.shape[1]) / 4).max())
                for zz in R.I[z]:
                    g = R.V[:, zz]
                    e2 = max(e2, np.abs(Q.conj().T @ (E @ g) - Q.conj().T @ g / 2).max())
                    s2slack.append((1 - 9 * R.c[zz]) - np.linalg.norm(Q.conj().T @ g) ** 2)
            x, z = [k for k in range(3) if k != y]
            QX, QZ = secs[x], secs[z]
            if QX.shape[1] and QZ.shape[1]:
                V = orth(np.hstack([QX, QZ])); lhs = 4 * np.real(np.trace(V.conj().T @ E2 @ V))
                U, s, Wh = np.linalg.svd(QX.conj().T @ QZ); A_ = QX @ U; B_ = QZ @ Wh.conj().T
                ts = []
                for i, cc in enumerate(s):
                    if 1e-9 < cc < 1 - 1e-9:
                        a, b = A_[:, i], B_[:, i]
                        num = np.vdot(b, a) * np.vdot(a, R.Pi[z] @ (R.Pi[x] @ b))   # phase-invariant form
                        ts.append(num.real / (1 - abs(np.vdot(a, b)) ** 2))
                rhs = V.shape[1] - 8 * sum(ts)
                e3 = max(e3, abs(lhs - rhs))
                bud = len(R.I[y]) - 9
                lines.append("Y=%d dimV=%d 4tr=%.4f budget=%d max t=%.4f %s" % (
                    y, V.shape[1], lhs, bud, max(ts) if ts else 0,
                    "OK" if lhs <= bud + 1e-9 and (not ts or max(ts) <= 0.125 + 1e-12) else "VIOLATION"))
        print("   %-48s S1 %.0e  <q|Eg_z>=<q|g_z>/2 %.0e  S2 min slack %.3f  S3 formula %.0e | %s" % (
            R.name, e1, e2, min(s2slack) if s2slack else np.nan, e3, "; ".join(lines)))


# ---------------------------------------------------------------- TRINE
def part_trine(Rs):
    print("== TRINE: random u in the kappa=1/2 eigenspace of (S_X-psi, S_Y-psi); if w=u-v in S_Z and Pi_Z u = <w|u>w, "
          "Pi_Z v = <w|v>w then Eu=Ev=Ew=0")
    for R in Rs:
        D = R.D; P = R.P; out = []
        for (x, y) in itertools.permutations(range(3), 2):
            z = 3 - x - y
            Xp = orth(R.Pi[x] - P); M = Xp.conj().T @ R.Pi[y] @ Xp
            w_, U = np.linalg.eigh((M + M.conj().T) / 2)
            K = Xp @ U[:, np.abs(w_ - 0.25) < 1e-8]
            if K.shape[1] == 0: continue
            nh = nfail = 0; emax = 0; hfail = 0
            for _ in range(20):
                u = K @ (rng.normal(size=K.shape[1]) + 1j * rng.normal(size=K.shape[1])); u /= np.linalg.norm(u)
                v = 2 * R.Pi[y] @ u; w = u - v
                hyp = (np.linalg.norm(R.Pi[z] @ w - w) < 1e-8 and np.linalg.norm(R.Pi[z] @ u - np.vdot(w, u) * w) < 1e-8
                       and np.linalg.norm(R.Pi[z] @ v - np.vdot(w, v) * w) < 1e-8)
                if hyp:
                    nh += 1; emax = max(emax, np.linalg.norm(R.E @ u), np.linalg.norm(R.E @ v), np.linalg.norm(R.E @ w))
                else:
                    hfail += 1
            out.append("(%d,%d;%d) dim%d hyp %d/20 maxE %.0e" % (x, y, z, K.shape[1], nh, emax))
        print("   %-48s %s" % (R.name, " | ".join(out)))


# ---------------------------------------------------------------- KY FAN (SC ingredients)
def part_kyfan(Rs):
    print("== SC ingredients: E = T on S_Z - psi; 4tr(P_W E^2) = |Z|-9-4tr(P_V E^2); Ky Fan")
    for R in Rs:
        B = [orth(R.V[:, I]) for I in R.I]; D = R.D; psi = R.psi.reshape(-1, 1); E = R.E
        res = []
        for z in range(3):
            x, y = [k for k in range(3) if k != z]
            parts = [M for M in (perp_in(B[z], B[x]), perp_in(B[z], B[y])) if M.shape[1]]
            V = orth(np.hstack(parts)) if parts else np.zeros((D, 0))
            W = perp_in(B[z], np.hstack([V, psi]))
            T = R.Pi[x] + R.Pi[y] - 0.5 * np.eye(D)
            Zp = perp_in(B[z], psi)
            eT = np.abs(E @ Zp - T @ Zp).max()
            trW = 4 * np.real(np.trace(W.conj().T @ E @ E @ W)) if W.shape[1] else 0
            trV = 4 * np.real(np.trace(V.conj().T @ E @ E @ V)) if V.shape[1] else 0
            ident = abs(trW - (len(R.I[z]) - 9 - trV))
            Bp = orth(np.eye(D) - psi @ psi.conj().T)
            ev = np.sort(np.linalg.eigvalsh(Bp.conj().T @ T @ T @ Bp))
            kf = 4 * ev[:W.shape[1]].sum()
            res.append("Z=%d dimW=%d |E-T|=%.0e id %.0e KF %.4f<=%.4f %s" % (
                z, W.shape[1], eT, ident, kf, trW, "OK" if kf <= trW + 1e-9 else "FAIL"))
        print("   %-48s %s" % (R.name, " | ".join(res)))


# ---------------------------------------------------------------- CONN
def components(Abip, X, Y):
    nodes = list(X) + list(Y); seen = set(); comps = []
    for s in nodes:
        if s in seen: continue
        stack = [s]; comp = []; seen.add(s)
        while stack:
            v = stack.pop(); comp.append(v)
            for w in nodes:
                if w not in seen and Abip[v, w]:
                    seen.add(w); stack.append(w)
        comps.append(comp)
    return comps


def part_conn(Rs):
    print("== CONN: #components of pair support <= dim(S_X cap S_Y); isolated vertices only with c = 0")
    for R in Rs:
        A = adj(R); B = [orth(R.V[:, I]) for I in R.I]; out = []
        for (x, y) in itertools.combinations(range(3), 2):
            comps = components(A, R.I[x], R.I[y]); k = inter(B[x], B[y]).shape[1]
            iso = [c[0] for c in comps if len(c) == 1]
            posiso = [v for v in iso if R.c[v] > 1e-12]
            poscomps = [c for c in comps if R.c[c].sum() > 1e-12]
            flag = "OK" if len(comps) <= k and not iso else ("OK(pos)" if len(poscomps) <= k and not posiso else "FAIL")
            out.append("(%d,%d) comps %d k %d iso %d %s" % (x, y, len(comps), k, len(iso), flag))
        print("   %-48s %s" % (R.name, " | ".join(out)))


# ---------------------------------------------------------------- HALL
def part_hall(Rs):
    print("== HALL: c(S) <= c(N_Y(S)) (300 random subsets per ordered pair) and P_S psi = P_S P_N(S) psi")
    for R in Rs:
        A = adj(R); mins = 1e9; e = 0
        for (x, y) in itertools.permutations(range(3), 2):
            X = R.I[x]
            for _ in range(300):
                k = int(rng.integers(1, len(X) + 1)); S = list(rng.choice(X, size=k, replace=False))
                N = [b for b in R.I[y] if A[S, b].any()]
                mins = min(mins, R.c[N].sum() - R.c[S].sum())
                PS = orth(R.V[:, S]); PN = orth(R.V[:, N]) if N else np.zeros((R.D, 0))
                lhs = PS @ (PS.conj().T @ R.psi); rhs = PS @ (PS.conj().T @ (PN @ (PN.conj().T @ R.psi)))
                e = max(e, np.abs(lhs - rhs).max())
        print("   %-48s min slack c(N)-c(S) = %.4f   identity err %.0e" % (R.name, mins, e))


# ---------------------------------------------------------------- DEG1
def part_deg1(Rs):
    print("== DEG1: 2<g_a|E|y_R> = <g_a|psi>(1-3c(R)) and chain c_a(1-3c(R))^2 <= 4||E y_R||^2; min degree")
    for R in Rs:
        A = adj(R); o = sv(R); e = 0; slack = 1e9; mindeg = 99
        for a in range(R.n):
            for y in range(3):
                if y == R.ctx[a]: continue
                Rr = [b for b in R.I[y] if A[a, b]]; mindeg = min(mindeg, len(Rr))
                yR = sum((R.V[:, b] * np.conj(o[b]) for b in Rr), np.zeros(R.D, dtype=complex))
                # y_R = sum g_b <g_b|psi>
                yR = sum((R.V[:, b] * o[b] for b in Rr), np.zeros(R.D, dtype=complex))
                cR = R.c[Rr].sum()
                e = max(e, abs(2 * np.vdot(R.V[:, a], R.E @ yR) - o[a] * (1 - 3 * cR)))
                slack = min(slack, 4 * np.linalg.norm(R.E @ yR) ** 2 - R.c[a] * (1 - 3 * cR) ** 2)
        print("   %-48s identity err %.0e  chain min slack %.2e  min |N_Y(a)| = %d" % (R.name, e, slack, mindeg))


# ---------------------------------------------------------------- PARSEVAL
def part_parseval(Rs):
    print("== PARSEVAL: Q_Z^X cap Q_Z^Y = S_Z cap J_XY; E l = -l/2 on L = S_Z cap J; ||P_L g_z||^2 <= 1-9c_z; "
          "frame facts when J subset S_Z")
    for R in Rs:
        B = [orth(R.V[:, I]) for I in R.I]; D = R.D; out = []
        for z in range(3):
            x, y = [k for k in range(3) if k != z]
            S = orth(np.hstack([B[x], B[y]])); J = perp_in(orth(np.eye(D)), S)
            QX = perp_in(B[z], B[x]); QY = perp_in(B[z], B[y])
            I1 = inter(QX, QY) if QX.shape[1] and QY.shape[1] else np.zeros((D, 0))
            L = inter(B[z], J) if J.shape[1] else np.zeros((D, 0))
            same = I1.shape[1] == L.shape[1] and (L.shape[1] == 0 or np.linalg.norm(L @ L.conj().T - I1 @ I1.conj().T) < 1e-7)
            eL = np.abs(R.E @ L + L / 2).max() if L.shape[1] else 0
            sl = min((1 - 9 * R.c[g]) - np.linalg.norm(L.conj().T @ R.V[:, g]) ** 2 for g in R.I[z]) if L.shape[1] else np.nan
            Jin = J.shape[1] > 0 and np.linalg.norm(R.Pi[z] @ J - J) < 1e-7
            msg = "Z=%d dimJ=%d dim(QX^QY)=%d dimL=%d same %s El %.0e slack %.3f" % (z, J.shape[1], I1.shape[1], L.shape[1], same, eL, sl)
            if Jin:
                PS = S @ S.conj().T; F = PS @ R.V[:, R.I[z]]
                Vsp = inter(B[z], S); frame = np.abs(F @ F.conj().T - Vsp @ Vsp.conj().T).max()
                cb = max(R.c[g] - np.linalg.norm(F[:, i]) ** 2 / 9 for i, g in enumerate(R.I[z]))
                msg += " [J in S_Z: Parseval err %.0e, max c - |f|^2/9 = %.1e, dim V=%d]" % (frame, cb, Vsp.shape[1])
            out.append(msg)
        print("   %-48s %s" % (R.name, " | ".join(out)))


# ---------------------------------------------------------------- MERGEQ: contraction of a D-independent class
def dgraph(R, x):
    A = adj(R); X = R.I[x]; others = [k for k in range(3) if k != x]
    Dm = np.zeros((len(X), len(X)), dtype=bool)
    for i, a in enumerate(X):
        for j, b in enumerate(X):
            if i == j: continue
            for (y, z) in (others, others[::-1]):
                Ny = [w for w in R.I[y] if A[a, w]]; Nz = [w for w in R.I[z] if A[b, w]]
                if Ny and Nz and A[np.ix_(Ny, Nz)].any(): Dm[i, j] = True
    return Dm


def part_merge(Rs):
    print("== MERGEQ: D_X non-edges; contract one (Prop 3.13) and validate; twins after split are D-non-adjacent")
    for R in Rs:
        out = []
        for x in range(3):
            Dm = dgraph(R, x); X = R.I[x]
            non = [(X[i], X[j]) for i in range(len(X)) for j in range(i + 1, len(X)) if not Dm[i, j]]
            msg = "X=%d |X|=%d D-nonedges %d" % (x, len(X), len(non))
            if non:
                K = list(non[0]); M = merge(R, K); err, tri = validate(M)
                msg += " merged: sizes %s err %.0e tri %d dim %d->%d" % (tuple(len(I) for I in M.I), err, tri, rank(R), rank(M))
            out.append(msg)
        print("   %-48s %s" % (R.name, " | ".join(out)))


# ---------------------------------------------------------------- NOGO: Fillmore zero-diagonal basis
def zero_diag_basis(H, tol=1e-12):
    """ONB of C^n in which the trace-zero Hermitian H has zero diagonal (constructive Fillmore)."""
    n = H.shape[0]; Bs = np.eye(n, dtype=complex); out = []
    for _ in range(n - 1):
        Hc = Bs.conj().T @ H @ Bs; d = np.real(np.diag(Hc))
        i, j = int(np.argmax(d)), int(np.argmin(d))
        if abs(d[i]) < tol and abs(d[j]) < tol:
            x = Bs[:, 0]
        else:  # unit vector in span(e_i, e_j) with zero quadratic form: cos/sin mix
            hii, hjj, hij = d[i], d[j], Hc[i, j]
            ph = np.exp(-1j * np.angle(hij)) if abs(hij) > 0 else 1
            # f(t) = <cos t e_i + sin t ph e_j|H|...> continuous from hii >= 0 to hjj <= 0
            lo, hi = 0.0, np.pi / 2
            f = lambda t: (np.cos(t) ** 2 * hii + np.sin(t) ** 2 * hjj + 2 * np.cos(t) * np.sin(t) * np.real(ph * hij))
            for _ in range(200):
                mid = (lo + hi) / 2
                if f(mid) > 0: lo = mid
                else: hi = mid
            t = (lo + hi) / 2; x = np.cos(t) * Bs[:, i] + np.sin(t) * ph * Bs[:, j]
        out.append(x)
        Q = orth(np.column_stack(out)); Bs = perp_in(np.eye(n, dtype=complex), Q)
    out.append(Bs[:, 0]); return np.column_stack(out)


def part_nogo(Rs):
    print("== NOGO: Fillmore: for S_C and T = Pi_A Pi_B + Pi_B Pi_A, an ONB of S_C with zero T-diagonal")
    for R in Rs[:7]:
        for z in range(3):
            x, y = [k for k in range(3) if k != z]
            Bz = orth(R.V[:, R.I[z]]); T = R.Pi[x] @ R.Pi[y] + R.Pi[y] @ R.Pi[x]
            H = Bz.conj().T @ T @ Bz; tr = np.real(np.trace(H))
            Ub = zero_diag_basis(H - tr / H.shape[0] * np.eye(H.shape[0]))
            Hn = Ub.conj().T @ H @ Ub
            print("   %-40s Z=%d tr(Pi_Z T)=%.1e  max|diag| new basis %.1e  unitary err %.0e" % (
                R.name, z, tr, np.abs(np.diag(Hn)).max(), np.abs(Ub.conj().T @ Ub - np.eye(H.shape[0])).max()))


if __name__ == "__main__":
    Rs = realizations()
    parts = sys.argv[1:] or ["split", "sector", "trine", "kyfan", "conn", "hall", "deg1", "parseval", "merge", "nogo"]
    for p in parts:
        globals()["part_" + p](Rs)
