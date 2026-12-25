r"""Referee (round7 verify-eight3): independent synthetic eight-plane models of H8 type.
Own construction (not the round-5 builder): psi = e0, trine planes T_j = span(e_{2j-1}, e_{2j}) with A-, Y-, Z-lines
at mutual overlap -1/2, tail R = C^r (r = 3, 4, 5) containing l, yh1, yh2, zh1, zh2 with the relations of
Theorem 3.76(b)(3) (<yh1|l> = sqrt(nuY), <zh1|l> = sqrt(nuZ), <yh2|l> = <zh2|l> = 0, <yh1|zh1> = 0, tau_Y, tau_Z > 0).
Random unitary event bases in S_A (10), S_Y (11), S_Z (11), rephased to s > 0.  No GHZ (triangle-free) condition:
only the operator/matrix identities are testable here.
Tests: G = U_A^* D U_X, 2K = U_A^* D' U_X (explicit D, D'), N N^*, N^* N, spectra, G(2K)^*, G G^*, (2K)(2K)^*
(off-diagonal forms), full-sum (R) and (C), frames, the u-formula consequence of |N| = |M| (only valid with G o K = 0,
so NOT expected here), G_YZ invertible, YZRANK formula and rank <= 3, kernel of G_AX = C conj(b), rank 10."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
rng = np.random.default_rng(20261225)
W = {}
def rec(k, v):
    v = float(v); o = W.get(k, (-np.inf, np.inf, 0)); W[k] = (max(o[0], v), min(o[1], v), o[2] + 1)
def runit(n, real=False):
    Z = rng.normal(size=(n, n)) + (0 if real else 1j * rng.normal(size=(n, n)))
    Q, Rr = np.linalg.qr(Z); return Q * (np.diag(Rr) / abs(np.diag(Rr)))
def unit(v): return v / np.linalg.norm(v)
def model(r, nuY, nuZ, real=False):
    d = 17 + r; e = np.eye(d, dtype=complex)
    psi = e[0]; c3 = np.sqrt(3) / 2
    u = [e[2 * j + 1] for j in range(8)]
    v = [-.5 * e[2 * j + 1] + c3 * e[2 * j + 2] for j in range(8)]
    w = [-.5 * e[2 * j + 1] - c3 * e[2 * j + 2] for j in range(8)]
    R0 = 17
    def rv(k):  # random vector in tail coordinates R0+k .. d-1
        x = np.zeros(d, complex); m = d - R0 - k
        x[R0 + k:] = rng.normal(size=m) + (0 if real else 1j * rng.normal(size=m)); return x
    l = e[R0]
    yh1 = np.sqrt(nuY) * l + np.sqrt(1 - nuY) * e[R0 + 1]
    p = -np.sqrt(nuY * nuZ / (1 - nuY)); q2 = (1 - nuY - nuZ) / (1 - nuY)
    qv = unit(rv(2)) * np.sqrt(q2)
    zh1 = np.sqrt(nuZ) * l + p * e[R0 + 1] + qv
    # yh2: unit, orthogonal to l and yh1 -> in coords >= R0+2; choose with positive overlap with zh1
    yh2 = unit(rv(2)); ov = np.vdot(yh2, zh1); yh2 = yh2 * (ov / abs(ov))
    # zh2: unit, orthogonal to l and zh1, positive overlap with yh1
    t = rv(1); t = t - np.vdot(zh1 - np.sqrt(nuZ) * l, t) / np.linalg.norm(zh1 - np.sqrt(nuZ) * l) ** 2 * (zh1 - np.sqrt(nuZ) * l)
    t[R0] = 0; zh2 = unit(t); ov = np.vdot(zh2, yh1); zh2 = zh2 * (ov / abs(ov))
    BA = np.column_stack([psi] + u + [l]); BY = np.column_stack([psi] + v + [yh1, yh2]); BZ = np.column_stack([psi] + w + [zh1, zh2])
    out = {}
    for name, B in (("A", BA), ("Y", BY), ("Z", BZ)):
        U = runit(B.shape[1], real); ph = U[0] / abs(U[0]); U = U / ph   # psi-row positive
        out[name] = (B, U, B @ U)
    return d, psi, l, (yh1, yh2), (zh1, zh2), out
for trial in range(60):
    r = [3, 4, 5][trial % 3]; real = trial % 4 == 0
    while True:
        nuY, nuZ = rng.uniform(0.02, 0.98, 2)
        if nuY + nuZ < 0.995: break
    d, psi, l, (yh1, yh2), (zh1, zh2), out = model(r, nuY, nuZ, real)
    # sanity of the tail relations
    rec("tail: <yh1|zh1> = 0, <yh2|l> = <zh2|l> = 0, orthonormality", max(abs(np.vdot(yh1, zh1)), abs(np.vdot(yh2, l)), abs(np.vdot(zh2, l)), abs(np.vdot(yh1, yh2)), abs(np.vdot(zh1, zh2)), abs(np.linalg.norm(zh1) - 1)))
    rec("tail: tau_Y, tau_Z (min, must be > 0)", -min(np.vdot(yh2, zh1).real, np.vdot(zh2, yh1).real))
    BA, UA, VA = out["A"]; P = np.outer(psi, psi.conj())
    Pi = {k: out[k][2] @ out[k][2].conj().T for k in out}
    E = Pi["A"] + Pi["Y"] + Pi["Z"] - 1.5 * np.eye(d) - 1.5 * P
    h = E @ l
    rec("rank of E on S_A is one: 2nd singular value", np.linalg.svd(E @ VA, compute_uv=False)[1])
    lam = l.conj() @ VA; s = (psi.conj() @ VA).real
    y = np.vstack([3 * s, lam])
    rec("frame sum_A y y^* = diag(9,1)", abs(y @ y.conj().T - np.diag([9, 1])).max())
    rec("||h|| = 1/2", abs(np.linalg.norm(h) - .5))
    for X, Xp, xh, xhp, nu, nup in (("Y", "Z", (yh1, yh2), (zh1, zh2), nuY, nuZ), ("Z", "Y", (zh1, zh2), (yh1, yh2), nuZ, nuY)):
        BX, UX, VX = out[X]; PXp = Pi[Xp]
        tau = np.vdot(xhp[0], xh[1]).real          # <xh'_1|xh_2>
        chi = 2 * np.sqrt(nup) * tau; om = nu + chi ** 2
        G = VA.conj().T @ VX; K = VA.conj().T @ PXp @ VX
        D = np.zeros((10, 11)); D[0, 0] = 1; D[1:9, 1:9] = -.5 * np.eye(8); D[9, 9] = np.sqrt(nu)
        Dp = np.zeros((10, 11)); Dp[0, 0] = 2; Dp[1:9, 1:9] = .5 * np.eye(8); Dp[9, 10] = chi
        rec("G = U_A^* D U_X", abs(G - UA.conj().T @ D @ UX).max())
        rec("2K = U_A^* D' U_X", abs(2 * K - UA.conj().T @ Dp @ UX).max())
        phi = (2 * Pi[X] @ h).conj() @ VX; sX = (psi.conj() @ VX).real
        ax = xh[0].conj() @ VX; bx = xh[1].conj() @ VX
        rec("phi = sqrt(nu) a + chi b", abs(phi - (np.sqrt(nu) * ax + chi * bx)).max())
        rec("omega = sum|phi|^2", abs((abs(phi) ** 2).sum() - om))
        M = 3 * np.outer(s, sX) + np.outer(lam.conj(), phi)
        rec("G + 2K = M", abs(G + 2 * K - M).max())
        N = G - 2 * K
        rec("N N^* = I - (1-om) conj(lam) lam^T", abs(N @ N.conj().T - (np.eye(10) - (1 - om) * np.outer(lam.conj(), lam))).max())
        PXR = np.outer(ax.conj(), ax) + np.outer(bx.conj(), bx)
        phip = np.sqrt(nu) * ax - chi * bx
        rec("phi' = 2<l|g_x> - phi", abs(phip - (2 * (l.conj() @ VX) - phi)).max())
        rec("N^*N = I - P_XR + conj(phi') phi'^T", abs(N.conj().T @ N - (np.eye(11) - PXR + np.outer(phip.conj(), phip))).max())
        ev = np.sort(np.linalg.eigvalsh(N.conj().T @ N)); rec("spectrum N^*N = (0, om, 1^9)", abs(ev - np.sort(np.r_[0, om, np.ones(9)])).max())
        off = ~np.eye(10, dtype=bool)
        YY = y.conj().T @ y   # (a,a') = y_a^* y_a'
        rec("G(2K)^* offdiag = y_a^* y_a'/4", abs((G @ (2 * K).conj().T - YY / 4)[off]).max())
        rec("G G^* offdiag = y^* diag(1/12, nu-1/4) y'", abs((G @ G.conj().T - y.conj().T @ np.diag([1 / 12, nu - .25]) @ y)[off]).max())
        rec("2K(2K)^* offdiag = y^* diag(5/12, chi^2-1/4) y'", abs((4 * K @ K.conj().T - y.conj().T @ np.diag([5 / 12, chi ** 2 - .25]) @ y)[off]).max())
        xt = np.vstack([sX, phi])
        rec("frame sum_X xt xt^* = diag(1, omega)", abs(xt @ xt.conj().T - np.diag([1, om])).max())
        rec("(R) full sum: sum_x xt_x conj(G_ax) = (s_a, nu lam_a)", abs(xt @ G.conj().T - np.vstack([s, nu * lam])).max())
        rec("(C) full sum: sum_a y_a G_ax = (3 s_x, <l|g_x>)", abs(y @ G - np.vstack([3 * sX, l.conj() @ VX])).max())
        rec("Pi_A 2 Pi_X h = nu l", abs(Pi["A"] @ (2 * Pi[X] @ h) - nu * l).max())
        sv = np.linalg.svd(G, compute_uv=False); rec("rank G_AX = 10: smallest sv (want > 0)", -sv.min())
        rec("G_AX conj(b) = 0", abs(G @ bx.conj()).max())
        # u-formula (only valid with G o K = 0): report how far, for information
        rec("[info, not expected] u-formula residual without triangle-freeness", abs(1 - 9 * sX ** 2 - (abs(ax) ** 2 + abs(bx) ** 2 + 4 * np.sqrt(nu) * chi * (ax.conj() * bx).real)).max())
    BY, UY, VY = out["Y"]; BZ, UZ, VZ = out["Z"]
    GYZ = VY.conj().T @ VZ; KYZ = VY.conj().T @ Pi["A"] @ VZ
    rec("G_YZ invertible: -smallest singular value (want < 0)", -np.linalg.svd(GYZ, compute_uv=False).min())
    PYR = np.column_stack([yh1, yh2]); PZR = np.column_stack([zh1, zh2])
    gyR = PYR @ (PYR.conj().T @ VY); gzR = PZR @ (PZR.conj().T @ VZ)
    sY = (psi.conj() @ VY).real; sZ = (psi.conj() @ VZ).real
    rhs = 3 * np.outer(sY, sZ) + gyR.conj().T @ (np.eye(d) + 2 * np.outer(l, l.conj())) @ gzR
    rec("YZRANK formula G_YZ + 2K^YZ", abs(GYZ + 2 * KYZ - rhs).max())
    svr = np.linalg.svd(GYZ + 2 * KYZ, compute_uv=False)
    rec("YZRANK: 4th singular value (want 0)", svr[3]); rec("YZRANK: 3rd singular value (info)", -svr[2])
    T2 = np.array([[np.vdot(yh1, zh1), np.vdot(yh1, zh2)], [np.vdot(yh2, zh1), np.vdot(yh2, zh2)]])
    rec("tail block [[0,tau_Z],[tau_Y,rho]]: |entry 11|", abs(T2[0, 0])); rec("tail block det = -tau_Y tau_Z", abs(np.linalg.det(T2) + T2[0, 1] * T2[1, 0]))
for k, v in W.items(): print("  %-66s max %.2e  min %.2e  (%d)" % (k, v[0], v[1], v[2]))
