"""seven9: d = 20 analogue of Delta_BC = det Omega_B (d = 19).  L2 = span(l, e), E' = ll^T - ee^T, rho^2 = 1 - t^2.
For an ONB {g_b} of S_B, u_b = 4||E g_b||^2 = 4 rho^2 ||P_L2 g_b||^2 (f perp S_B).  Compare Delta_BC with
16 rho^4 det(P_L2 Pi_B P_L2) (= sum_{b<b'} of u_b u_b' sin^2 angle), and with the same for C."""
import numpy as np
src = open('/home/user/threecontext/search/minimality_work/round9/seven9/check_trine9.py').read().split('nm = 0')[0]
ns = {}; exec(src, ns)
rat = []; err = 0
for _ in range(400):
    M = ns['model'](False); d = M['d']; I = np.eye(d); psi = M['psi']; P = np.outer(psi, psi)
    PA, PB, PC = ns['proj'](M['SA']), ns['proj'](M['SB']), ns['proj'](M['SC'])
    E = PA + PB + PC - 1.5 * I - 1.5 * P; l = M['l']; e_ = M['bp'] + M['cp']; t = e_ @ l
    Lb = np.linalg.qr(np.array([e_, l]).T)[0]; rho2 = 1 - t * t
    DBC = 4 * np.trace(PB @ E @ PC @ E) - 2 * np.trace(PB @ PC @ E)
    OB = Lb.T @ PB @ Lb; OC = Lb.T @ PC @ Lb
    err = max(err, abs(4 * rho2 * np.trace(OB) - 1), abs(4 * rho2 * np.trace(OC) - 1))
    qB = 16 * rho2 ** 2 * np.linalg.det(OB); qC = 16 * rho2 ** 2 * np.linalg.det(OC)
    rat.append((DBC, qB, qC, rho2, M['a'], t))
rat = np.array(rat)
print("max |4 rho^2 tr Omega' - 1| =", err)
print("max Delta_BC - qB =", (rat[:, 0] - rat[:, 1]).max(), " max Delta_BC - qC =", (rat[:, 0] - rat[:, 2]).max())
print("ratio Delta/qB range:", (rat[:, 0] / rat[:, 1]).min(), (rat[:, 0] / rat[:, 1]).max())
print("qB - qC max abs:", np.abs(rat[:, 1] - rat[:, 2]).max())
# guess: qB = 16 rho^4 * (3a/4)/(?)...
print("qB / (3a/4) range:", (rat[:, 1] / (0.75 * rat[:, 4])).min(), (rat[:, 1] / (0.75 * rat[:, 4])).max())
print("qB*4rho^2 ... qB/(3a rho^2) range:", (rat[:, 1] / (3 * rat[:, 4] * rat[:, 3])).min(), (rat[:, 1] / (3 * rat[:, 4] * rat[:, 3])).max())
