"""Part E: eight-plane subspace configuration (psi + 8 trine planes + tail R = span(l, Y_R, Z_R), dim Y_R = dim Z_R = 2,
i.e. the (10,11,11) shape of RK1-8) with nu_Y = 1/4: kappa = 0, n_t = 8, but the principal cosine 1/2 of (A', Y') has
multiplicity 9.  Subspace level only (no events): shows that 'multiplicity exactly 8' in RK1-CHAR does not follow
from the rank-one / plane data.  Also checks RK1-8(c),(d) tail statements on random such configurations."""
import numpy as np
rng = np.random.default_rng(5); S3 = np.sqrt(3)
def kernel_within(Q, M, tol=1e-9):
    _, s, vh = np.linalg.svd(M @ Q); r = int((s > tol).sum()); return Q @ vh[r:].conj().T
def run(nuY, s_ang, extra_dim=2):
    k = 3 + extra_dim; d = 17 + k
    Qf = np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))[0]; e = lambda i: Qf[:, i]
    psi = e(0)
    tA = [e(1 + 2*j) for j in range(8)]; tY = [0.5*e(1+2*j) + S3/2*e(2+2*j) for j in range(8)]; tZ = [0.5*e(1+2*j) - S3/2*e(2+2*j) for j in range(8)]
    T = [e(17 + i) for i in range(k)]
    l = T[0]; ct = np.sqrt(nuY); st = np.sqrt(1 - nuY)
    y1 = ct*T[0] + st*T[1]; y2 = (T[2] + 0.3j*T[3]) / np.linalg.norm([1, 0.3]) if k > 3 else T[2]
    # z1 = cos s l + sin s f, f perp l, with <y1|z1> = 0: ct cos s + st sin s <T1|f> = 0
    cs, ss = np.cos(s_ang), np.sin(s_ang)
    f1 = -ct*cs/(st*ss)                           # <T1|f>
    if abs(f1) > 1: return None
    rest = np.sqrt(1 - f1**2)
    f = f1*T[1] + rest*(0.6*T[2] + 0.8j*(T[4] if k > 4 else T[1]*0 + T[2]*0)) if k > 4 else f1*T[1] + rest*T[2]
    f /= np.linalg.norm(f)
    z1 = cs*l + ss*f
    z2 = T[k-1] + 0.5*T[1] + 0.4j*T[2]
    for v in (l, f): z2 = z2 - v*(v.conj() @ z2)
    z2 /= np.linalg.norm(z2)
    VA = np.column_stack([psi] + tA + [l]); VY = np.column_stack([psi] + tY + [y1, y2]); VZ = np.column_stack([psi] + tZ + [z1, z2])
    for V in (VY, VZ): assert np.abs(V.conj().T @ V - np.eye(V.shape[1])).max() < 1e-12
    PA, PY, PZ = VA@VA.conj().T, VY@VY.conj().T, VZ@VZ.conj().T; P = np.outer(psi, psi.conj())
    E = PA + PY + PZ - 1.5*np.eye(d) - 1.5*P
    Ap = np.column_stack(tA + [l]); U = kernel_within(Ap, E); U0 = kernel_within(U, PA @ (PY - PZ))
    cos2 = np.linalg.eigvalsh(Ap.conj().T @ PY @ Ap)
    kap = U @ U.conj().T @ (PY - PZ) @ l
    out = dict(trip=abs(np.trace(PA@PY@PZ)), rankEA=np.linalg.matrix_rank(E@VA, tol=1e-9), nt=U0.shape[1],
               kap=np.linalg.norm(kap), nuY=np.linalg.norm(PY@l)**2, mult=int(np.sum(abs(cos2-0.25) < 1e-9)),
               h2=abs(np.linalg.norm(E@l)**2 - 0.25))
    # RK1-8 (c): Y_R = span(Pi_Y l, Pi_Y Pi_Z l) orthogonal basis (when both nonzero)
    a, b = PY@l, PY@PZ@l
    out['PYl.PYPZl'] = abs(a.conj() @ b); out['|PYPZl|'] = np.linalg.norm(b); out['|PZPYl|'] = np.linalg.norm(PZ@PY@l)
    return out
for (nuY, s) in [(0.25, 1.2), (0.25, 1.4), (0.25, 0.9), (0.4, 1.3), (0.1, 1.0)]:
    print(nuY, s, run(nuY, s))
