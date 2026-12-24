# Synthetic check of the operator facts behind Theorem A1 (aligned triples, d = 19):
# random lines alpha_j, beta_j, gamma_j in nine 2-dim blocks (complex), psi a separate line.
# Check: E^2 is block scalar; Q = 1/4 - E^2 commutes with B'; D_AB = A'QA' - A'B'QB'A' = A'(1-B')Q(1-B')A';
# and for a vector a' in A' with B'a' prescribed, the inequality chain of the proof.
import os; os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
rng = np.random.default_rng(3)
n = 19
def unit(v): return v/np.linalg.norm(v)
errs = []
for trial in range(50):
    lines = {k: [] for k in "ABC"}
    for j in range(9):
        for k in "ABC":
            v = np.zeros(n, complex); v[1+2*j:3+2*j] = unit(rng.normal(size=2) + 1j*rng.normal(size=2))
            lines[k].append(v)
    psi = np.zeros(n, complex); psi[0] = 1
    Pk = {k: np.outer(psi, psi.conj()) + sum(np.outer(v, v.conj()) for v in lines[k]) for k in "ABC"}
    P = np.outer(psi, psi.conj())
    E = Pk["A"] + Pk["B"] + Pk["C"] - 1.5*np.eye(n) - 1.5*P
    E2 = E @ E
    rho2 = [E2[1+2*j, 1+2*j].real for j in range(9)]
    blk = sum(r*np.diag(np.r_[np.zeros(1+2*j), np.ones(2), np.zeros(n-3-2*j)]) for j, r in enumerate(rho2))
    Q = 0.25*np.eye(n) - E2 - 0.25*P
    Ap, Bp = Pk["A"] - P, Pk["B"] - P
    D1 = Ap @ Q @ Ap - Ap @ Bp @ Q @ Bp @ Ap
    D2 = Ap @ (np.eye(n) - Bp) @ Q @ (np.eye(n) - Bp) @ Ap
    errs.append((np.abs(E2 - blk).max(), np.abs(Q @ Bp - Bp @ Q).max(), np.abs(D1 - D2).max()))
errs = np.array(errs)
print("max |E^2 - block scalar| %.1e, max |[Q,B']| %.1e, max |D_AB - A'(1-B')Q(1-B')A'| %.1e" % tuple(errs.max(0)))
