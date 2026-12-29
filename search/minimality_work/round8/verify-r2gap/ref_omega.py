"""Referee: RG-OMEGA (i) and (ii) on random instances (independent of check_rg.py)."""
import numpy as np
rng = np.random.default_rng(3)
w = np.linspace(-1, 1, 2001); worst = 1e9
for it in range(6000):
    kind = it % 3
    if kind == 0:   # tr(M0 + w M1)_+ + a w
        n = rng.integers(2, 5); A = rng.normal(size=(n, n)); A = (A + A.T) / 2; B = rng.normal(size=(n, n)); B = (B + B.T) / 2
        fv = np.array([np.clip(np.linalg.eigvalsh(A + x * B), 0, None).sum() for x in w]) + rng.normal() * w
    elif kind == 1:  # max of affine functions
        a = rng.normal(size=5); b = rng.normal(size=5); fv = np.max(a[:, None] + b[:, None] * w[None, :], axis=0)
    else:            # convex quadratic + |w - w0|
        fv = rng.uniform(0, 2) * w ** 2 + rng.normal() * w + rng.uniform(0, 1) * np.abs(w - rng.uniform(-1, 1))
    c = rng.uniform(0, 2)
    lhs = (fv + c * np.sqrt(1 - w ** 2)).max(); f1, fm = fv[-1], fv[0]
    rhs = (f1 + fm) / 2 + np.sqrt(((f1 - fm) / 2) ** 2 + c * c)
    worst = min(worst, rhs - lhs)
print("RG-OMEGA (i): 6000 random convex f (3 families), min(rhs - lhs) = %.3e" % worst)
dev = 0
for it in range(20000):
    s = rng.choice([-1, 1], size=3); Q = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))[0]
    W = Q @ np.diag(s) @ Q.conj().T; V = np.linalg.qr(rng.normal(size=(3, 2)) + 1j * rng.normal(size=(3, 2)))[0]
    ev = np.linalg.eigvalsh(V.conj().T @ W @ V); dev = max(dev, min(np.abs(np.abs(ev) - 1)))
print("RG-OMEGA (ii): 20000 random 3x3 Hermitian unitaries compressed to random 2-planes: max over cases of min_i ||ev_i| - 1| = %.2e" % dev)
