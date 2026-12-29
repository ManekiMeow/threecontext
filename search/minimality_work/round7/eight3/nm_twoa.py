"""GUIDANCE: test E8-TWO-A ingredients on the pair-level near-miss (nu = 1): per A-event, n_a, c_a, the (R) first
component sum_{N(a)} c_x(3 + r_a conj f_x), and C8-F (|phi_x|^2 <= u_x) on the X side."""
import numpy as np
z = np.load("nearmiss_best.npy"); OA = z[:100].reshape(10, 10); OZ = z[100:221].reshape(11, 11); nu, k2 = z[221], z[222]
kap = np.sqrt(k2)
C = np.zeros((10, 11)); K = np.zeros((10, 11)); C[0, 0] = 1; K[0, 0] = 1
for j in range(1, 9): C[j, j] = -.5; K[j, j] = .25
C[9, 9] = np.sqrt(nu); K[9, 10] = kap / 2
G = OA.T @ C @ OZ; Kk = OA.T @ K @ OZ; M = G + 2 * Kk
sgA = np.sign(OA[0].sum()); sgZ = np.sign(OZ[0].sum())
sA = OA[0] * sgA; sZ = OZ[0] * sgZ
print("nu %.4f kappa^2 %.4f   min s_A %.3e  min s_X %.3e" % (nu, k2, sA.min(), sZ.min()))
# rank-2 decomposition M = 3 s_A s_X^T + lam phi^T: lam = OA[9], phi from M
lam = OA[9] * sgA * 1.0
R2 = M * sgA * sgZ - 3 * np.outer(sA, sZ)
phi = lam @ R2                     # since sum lam^2 = 1, sum s lam = 0 (orthonormal rows of OA)
print("rank-2 fit |M - 3ss^T - lam phi^T| = %.2e" % abs(R2 - np.outer(lam, phi)).max())
cA, cX = sA ** 2, sZ ** 2; uX = 1 - 9 * cX
sup = np.abs(G) > np.abs(Kk)
print("C8-F: max |phi_x|^2 - u_x = %.3e   omega = %.4f" % ((phi ** 2 - uX).max(), (phi ** 2).sum()))
for i in range(10):
    N = sup[i]; ra = lam[i] / sA[i]; t = cX * (3 + ra * phi / sZ)
    print("a%d n_a=%d c_a=%.4f  sum_N = %.4f  max term %.4f  bound (1+sqrt(1+r^2))/6 = %.4f" % (i, N.sum(), cA[i], t[N].sum(), t[N].max(), (1 + np.sqrt(1 + ra ** 2)) / 6))
