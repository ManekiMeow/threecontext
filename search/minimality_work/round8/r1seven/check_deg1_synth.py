"""Synthetic check of the algebra of R1-DEG1 (no degree-one event occurs in the test realizations): random unit
y_a = (3 s_a, lambda_a) (|lambda_a|^2 = u_a), random s_w > 0; phi from row 1 of Lambda_N x = (3 s_w, lambda_w) with
Lambda_N = y_a y_a^*; then delta = lambda_w - phi must equal -6 s_w s_a / conj(lambda_a)."""
import numpy as np
rng = np.random.default_rng(1); err = 0
for _ in range(10000):
    ua = rng.uniform(1e-3, 1); sa = np.sqrt((1 - ua) / 9); la = np.sqrt(ua) * np.exp(2j * np.pi * rng.uniform())
    sw = rng.uniform(1e-3, 1 / 3)
    phi = (3 * sw / (3 * sa) - 3 * sa * sw) / np.conj(la)      # row 1: 3 s_a (3 s_a s_w + conj(la) phi) = 3 s_w
    lw = la * (3 * sa * sw + np.conj(la) * phi)
    err = max(err, abs((lw - phi) - (-6 * sw * sa / np.conj(la))) / abs(6 * sw * sa / la))
print("R1-DEG1 algebra, 10000 random instances, max relative error %.1e" % err)
