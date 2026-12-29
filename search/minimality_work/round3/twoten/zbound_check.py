"""Entry 5b: for a pair (X,Y) with Y-sector Q = S_Y cap S_X^perp and third context Z, every z in Z satisfies
<E g_z|q> = <g_z|q>/2 for q in Q, hence ||P_Q g_z||^2 <= 4||P_{EQ-ish}..|| <= 1 - 9 c_z  (Cauchy-Schwarz with Lemma 1.1).
Precisely: ||P_Q g_z||^2 = 4||P_Q E g_z||^2 <= 4||E g_z||^2 = 1 - 9c_z."""
from lib import *
from sector_check import orth, nullspace_in
import numpy as np
worst = 0
for R in all_examples():
    bases = [orth(R.V[:, I]) for I in R.I]
    for y in range(3):
        for x in range(3):
            if x == y: continue
            z = 3 - x - y
            Q = nullspace_in(bases[y], bases[x])
            if Q.shape[1] == 0: continue
            G = R.V[:, R.I[z]]
            lhs = np.linalg.norm(Q.conj().T @ G, axis=0) ** 2
            mid = 4 * np.linalg.norm(Q.conj().T @ (R.E @ G), axis=0) ** 2
            rhs = 1 - 9 * R.c[R.I[z]]
            e1 = np.abs(lhs - mid).max(); slack = (rhs - lhs).min()
            worst = max(worst, e1)
            print("%-26s Y=%d X=%d Z=%d dimQ=%2d  | ||P_Q g||^2 - 4||P_Q E g||^2 | = %.1e   min(1-9c - ||P_Q g||^2) = %.4f"
                  % (R.name, y, x, z, Q.shape[1], e1, slack))
print("max identity error", worst)
