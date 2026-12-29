# explore the (i-gen) tail geometry: T = R^3, q = e1, B_T = span(e1,e2), C_T = span(e1,c), c = g e2 + h e3,
# l = (x1, x2, x3) with constraint x1^2 + g x2 z = 0, z = <c|l>.
import numpy as np
from scipy.optimize import brentq
np.set_printoptions(precision=5, suppress=True)
def tail(g, x1, x2):
    h = np.sqrt(1 - g*g)
    z = -x1**2/(g*x2)
    x3 = (z - g*x2)/h
    return np.array([x1, x2, x3]), z
rng = np.random.default_rng(1)
rows = []
for trial in range(20000):
    g = rng.uniform(0.02, 0.98); x1 = rng.uniform(0.01, 0.36); x2 = rng.uniform(0.01, 1)
    l, z = tail(g, x1, x2)
    if abs(np.linalg.norm(l) - 1) > 0.02: continue
    l = l/np.linalg.norm(l)
    # recompute exactly-normalised configuration by re-solving x2 for norm 1
    def f(t):
        ll, zz = tail(g, x1, t); return np.dot(ll, ll) - 1
    try:
        x2s = brentq(f, x2*0.8, min(x2*1.2, 1.5))
    except Exception:
        continue
    l, z = tail(g, x1, x2s)
    e1, e2, e3 = np.eye(3)
    c = g*e2 + np.sqrt(1-g*g)*e3
    A = np.outer(l, l); B = np.outer(e1, e1) + np.outer(e2, e2); C = np.outer(e1, e1) + np.outer(c, c)
    F = A + B + C; E = F - 1.5*np.eye(3)
    tr = np.trace(A @ B @ C)
    nuB = l @ B @ l; nuC = l @ C @ l
    epsB = 4*x1*nuB/x2s
    v2B = 2*B @ E @ l; v2C = 2*C @ E @ l
    DB = v2B @ v2B - nuB; DC = v2C @ v2C - nuC
    w = np.linalg.eigvalsh(F)
    # E^2 compressed to B_T and C_T: min eigenvalue
    PB = np.array([e1, e2]).T; PC = np.array([e1, c]).T
    mB = np.linalg.eigvalsh(PB.T @ E @ E @ PB).min(); mC = np.linalg.eigvalsh(PC.T @ E @ E @ PC).min()
    rows.append((g, x1, x2s, z, tr, nuB, nuC, epsB, DB, DC, w[0], w[1], w[2], mB, mC, v2B @ v2B, v2C @ v2C))
rows = np.array(rows)
print("samples", len(rows))
print("max |tr(ABC)|", np.abs(rows[:, 4]).max())
print("eps_B range", rows[:, 7].min(), rows[:, 7].max())
print("min eig of E^2 on B_T, C_T:", rows[:, 13].min(), rows[:, 14].min())
print("||v2B||^2 range", rows[:, 15].min(), rows[:, 15].max(), " ||v2C||^2 range", rows[:, 16].min(), rows[:, 16].max())
print("F_T eigenvalue ranges", rows[:, 10].min(), rows[:, 10].max(), rows[:, 11].min(), rows[:, 11].max(), rows[:, 12].min(), rows[:, 12].max())
print("nuB range", rows[:, 5].min(), rows[:, 5].max(), "nuC range", rows[:, 6].min(), rows[:, 6].max())
