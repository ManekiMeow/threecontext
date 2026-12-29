"""Neighbourhood equation (used for the degree-one bound F3):  for every event a and other context Y, R = N_Y(a),
y_R = sum_{b in R} g_b <g_b|psi>:   2<g_a|E|y_R> = <g_a|psi>(1 - 3c(R)).   For |R| = 1 this gives
c_a(1-3c_b)^2 <= (1-9c_b) c_b, i.e. c_a <= c_b(1-9c_b)/(1-3c_b)^2 <= 1/24."""
from lib import *
import numpy as np
for R in all_examples():
    A = adjacency(R); err = 0; minR = 99
    for a in range(R.n):
        ga = R.V[:, a]
        for y in range(3):
            if R.ctx[a] == y: continue
            nb = [b for b in R.I[y] if A[a, b]]; minR = min(minR, len(nb))
            yR = sum(R.V[:, b] * np.vdot(R.V[:, b], R.psi) for b in nb)
            lhs = 2 * np.vdot(ga, R.E @ yR); rhs = np.vdot(ga, R.psi) * (1 - 3 * R.c[nb].sum())
            err = max(err, abs(lhs - rhs))
    print("%-28s max error %.1e   min neighbourhood size %d" % (R.name, err, minR))
# the bound function
x = np.linspace(1e-6, 1 / 9, 200001); f = x * (1 - 9 * x) / (1 - 3 * x) ** 2
print("max_x x(1-9x)/(1-3x)^2 = %.6f at x = %.5f (1/24 = %.6f, 1/15 = %.5f)" % (f.max(), x[f.argmax()], 1 / 24, 1 / 15))
