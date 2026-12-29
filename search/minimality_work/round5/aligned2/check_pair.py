"""numerical sanity check of entry 12(a): for t, t' > 0 with t t' >= p (0 < p < 1): 1/(1+t) + 1/(1+t') <= 2/(1+sqrt p)."""
import numpy as np
rng = np.random.default_rng(3); worst = -1
for _ in range(200000):
    p = rng.uniform(1e-4, 0.999); t = np.exp(rng.uniform(-8, 8)); tp = p / t * np.exp(rng.exponential(0.5) * rng.integers(0, 2))
    worst = max(worst, 1 / (1 + t) + 1 / (1 + tp) - 2 / (1 + np.sqrt(p)))
print("max of LHS - RHS over 2e5 samples (should be <= 0): %.3e" % worst)
