"""R1-TRINE(a) on explicit x = 10 seven-plane subspace models with nu_BC = 1/4: build psi + 7 trines + N + R' from a
Gram-feasible (a, beta_B, beta_C) with beta_B beta_C = 3a/4, compute Delta_BC from projectors (3.91(c) trace formula),
compare with 4 nu_B nu_C - 3a/2 and the interval [9a^2 - 3a/2, 3a/4]; also nu_BC, theta_BC = 0 (cosines), a <= 1/4."""
import numpy as np
rng = np.random.default_rng(5)
def proj(vs): return sum(np.outer(v, v.conj()) for v in vs)
mx = dict(form=0, nu=0, cos=0); viol = 0; cnt = 0; amax = 0
for trial in range(4000):
    a = rng.uniform(0, 0.3); bB = rng.uniform(0.01, 1)
    if 3 * a / 4 / bB > 1: continue
    bC = 3 * a / 4 / bB
    Gm = np.array([[1 - a, bB, bC], [bB, 1, -0.5], [bC, -0.5, 1]])   # Gram of (l_perp, b', c'), <c'|l_perp> = beta_C
    w, U = np.linalg.eigh(Gm)
    if w.min() < -1e-12: continue
    cnt += 1; amax = max(amax, a)
    W = U * np.sqrt(np.clip(w, 0, None)); vecs3 = W.T          # columns of W.T are coordinates; vectors in R^3
    d = 1 + 14 + 2 + 3; e = np.eye(d); psi = e[0]
    tri = lambda k, ang: np.cos(ang) * e[1 + 2 * k] + np.sin(ang) * e[2 + 2 * k]
    m, ph = e[15], e[16]
    emb = lambda v: np.concatenate([np.zeros(17), v])
    lp, bp, cp = emb(vecs3[:, 0]), emb(vecs3[:, 1]), emb(vecs3[:, 2])
    al = np.sqrt(a); l = al * ph + lp; yN = m / 2 + np.sqrt(3) / 2 * ph; zN = m / 2 - np.sqrt(3) / 2 * ph
    SA = [psi] + [tri(k, 0) for k in range(7)] + [l, m]
    SB = [psi] + [tri(k, 2 * np.pi / 3) for k in range(7)] + [yN, bp]
    SC = [psi] + [tri(k, 4 * np.pi / 3) for k in range(7)] + [zN, cp]
    PA, PB, PC = proj(SA), proj(SB), proj(SC); P = np.outer(psi, psi)
    # sanity: orthonormal spans
    for S in (SA, SB, SC):
        Gs = np.array([[np.dot(x, y) for y in S] for x in S]); assert np.abs(Gs - np.eye(len(S))).max() < 1e-10
    trip = np.trace(PA @ PB @ PC) - 1 + 7 / 8
    assert abs(trip + 1 / 8) < 1e-10, trip            # tail triple constraint tr(P_AR P_BR P_CR) = -1/8
    E = PA + PB + PC - 1.5 * np.eye(d) - 1.5 * P
    DBC = 4 * np.trace(PB @ E @ PC @ E) - 2 * np.trace(PB @ PC @ E)
    nB = np.linalg.norm(PB @ l) ** 2; nC = np.linalg.norm(PC @ l) ** 2; nu = np.linalg.norm(PC @ bp) ** 2
    mx['form'] = max(mx['form'], abs(DBC - (4 * nB * nC - 1.5 * a))); mx['nu'] = max(mx['nu'], abs(nu - 0.25))
    if not (9 * a * a - 1.5 * a - 1e-12 <= DBC <= 0.75 * a + 1e-12): viol += 1
    # principal cosines of (B', C')
    VB = np.array(SB[1:]).T; VC = np.array(SC[1:]).T; k = np.linalg.svd(VB.T @ VC, compute_uv=False)
    mx['cos'] = max(mx['cos'], np.sum(np.abs(k ** 2 - 0.25)))
print("feasible models", cnt, "max a", round(amax, 4), "interval violations", viol, {k: '%.1e' % v for k, v in mx.items()})
