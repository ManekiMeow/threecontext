# D_AB := A'(1/4 - E^2)A' - A'B'(1/4 - E^2)B'A' on A'.  R_a = <a'|D_AB|a'> (identity I1).
# Is D_AB positive (semi)definite on A' in the examples?
from lib import *
for R_ in all_reals():
    E = R_.E; P = R_.P; D_ = R_.D
    Q = 0.25 * np.eye(D_) - E @ E
    out = []
    for k in range(3):
        for l in range(3):
            if l == k: continue
            Ap = R_.Pi[k] - P; Bp = R_.Pi[l] - P
            Dm = Ap @ Q @ Ap - Ap @ Bp @ Q @ Bp @ Ap
            # restrict to range of A'
            w, U = np.linalg.eigh(Ap); U = U[:, w > 0.5]
            ev = np.linalg.eigvalsh(U.conj().T @ Dm @ U)
            out.append((k, l, ev.min(), ev.max()))
    print(R_.name, " ".join("(%d,%d):[%.3f,%.3f]" % t for t in out))
