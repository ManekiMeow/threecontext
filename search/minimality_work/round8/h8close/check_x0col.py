# Numerical sanity check of the scalar steps of K2-X0COL (entry 18).
# For a in N_0 with one X_0-neighbour y (u = u_y in (0,1/4)) and W = Re(r conj f_x0):
#   rho >= k(u) = (5+W+4u)^2/(16u(1-u))  (when 5+W+4u>0), k decreasing on (0,1/4] for W > -2,
#   c(3+W) = (3+W)/(9+rho) < 1/6.
# We sample (W,u,phi-phase, extra slack in rho) and evaluate the bound directly.
import numpy as np
rng = np.random.default_rng(1)
worst = -1.0
mono_viol = 0
for _ in range(200000):
    W = rng.uniform(-2, 40)
    u = rng.uniform(1e-6, 0.25 - 1e-9)
    k = (5 + W + 4*u)**2/(16*u*(1-u))
    # monotonicity: compare with a slightly larger u
    u2 = min(u + rng.uniform(0, 0.25-u), 0.25)
    k2 = (5 + W + 4*u2)**2/(16*u2*(1-u2))
    if k2 > k*(1+1e-12): mono_viol += 1
    rho = k + rng.exponential(0.1)
    val = (3 + W)/(9 + rho)
    worst = max(worst, val)
# exact max of 3(V-3)/(27+V^2)
V = np.linspace(4, 200, 2000001)
g = 3*(V-3)/(27+V**2)
print("sampled max c(3+W):", worst, " (bound 1/6 = %.6f)" % (1/6))
print("max of 3(V-3)/(27+V^2) on [4,200]:", g.max(), "at V =", V[g.argmax()])
print("monotonicity violations:", mono_viol)
