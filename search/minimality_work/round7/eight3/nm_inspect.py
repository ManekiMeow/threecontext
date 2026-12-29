"""GUIDANCE: inspect the saved near-miss (nearmiss_best.npy): neighbourhoods, nesting, D_X, and the (3P) defect."""
import numpy as np
z = np.load("nearmiss_best.npy"); OA = z[:100].reshape(10, 10); OZ = z[100:221].reshape(11, 11); nu, k2 = z[221], z[222]
kap = np.sqrt(k2)
C = np.zeros((10, 11)); K = np.zeros((10, 11)); C[0, 0] = 1; K[0, 0] = 1
for j in range(1, 9): C[j, j] = -.5; K[j, j] = .25
C[9, 9] = np.sqrt(nu); K[9, 10] = kap / 2
G = OA.T @ C @ OZ; Kk = OA.T @ K @ OZ
sA = OA[0] * np.sign(OA[0].sum()); sZ = OZ[0] * np.sign(OZ[0].sum())
sup = np.abs(G) > np.abs(Kk)
NA = [set(np.nonzero(sup[i])[0]) for i in range(10)]
print("nu", nu, "kappa^2", k2)
for i in range(10): print(i, sorted(NA[i]), "c=%.4f" % sA[i] ** 2)
nest = [(i, j) for i in range(10) for j in range(10) if i != j and NA[i] <= NA[j]]
print("nested pairs", nest)
print("D_X edges", [(i, j) for i in range(10) for j in range(i + 1, 10) if not (NA[i] & NA[j])])
NX = [sorted(np.nonzero(sup[:, x])[0]) for x in range(11)]
print("X-neighbourhoods", NX)
