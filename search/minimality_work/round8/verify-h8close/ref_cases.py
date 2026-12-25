# Referee: brute-force check of the combinatorial case analysis of K2-CLOSE+ (theta* < 1/6).
# Each a in A_0 has a type (d_a in {1,2,3,4}, adjacency to x0). Linear constraints from the proven lemmas:
#  sum u = 1, u > 0; d=1 off x0: u > 1/4 (K2-DEG); d=1 on x0: u > 25/133; |N_0| in {1,2} (K2-SUB+(iii), K2-X0COL(i));
#  N_0 contains an event with d >= 2 (K2-X0COL); |N_0| = 2 => sum_{N_0} u >= 1 - 3 theta (COLB at x0);
#  D = sum_{d=1}(1-u) >= 2 - 3 theta (K2-SUB); m_4 = sum d - 12 in [0,4]; H (m_4 - 1) <= 3 theta (K2-M4).
# Strict inequalities with margin eps. theta = 1/6 (worst case, constraints monotone in theta).
import itertools
from fractions import Fraction as Fr
from scipy.optimize import linprog
import numpy as np
import sys
th = float(sys.argv[1]) if len(sys.argv) > 1 else 1/6 - 1e-6; eps = 1e-6
types = [(d, adj) for d in (1, 2, 3, 4) for adj in (0, 1)]
surv = []
for combo in itertools.combinations_with_replacement(range(len(types)), 8):
    ev = [types[i] for i in combo]
    n0 = sum(adj for d, adj in ev)
    if n0 not in (1, 2): continue
    if not any(adj and d >= 2 for d, adj in ev): continue
    m4 = sum(d for d, adj in ev) - 12
    if not (0 <= m4 <= 4): continue
    # LP: variables u_1..u_8
    A_ub = []; b_ub = []
    A_eq = [[1] * 8]; b_eq = [1]
    lb = []
    for d, adj in ev:
        if d == 1 and not adj: lb.append(0.25 + eps)
        elif d == 1 and adj: lb.append(25 / 133 + eps)
        else: lb.append(eps)
    one = [1 if d == 1 else 0 for d, adj in ev]
    # D = sum_{d=1} (1 - u) >= 2 - 3th  <=>  sum_{d=1} u <= p1 - 2 + 3th
    p1 = sum(one); A_ub.append(one); b_ub.append(p1 - 2 + 3 * th)
    # H (m4 - 1) <= 3 th
    if m4 - 1 > 0: A_ub.append([o * (m4 - 1) for o in one]); b_ub.append(3 * th)
    if n0 == 2:
        A_ub.append([-adj for d, adj in ev]); b_ub.append(-(1 - 3 * th))
    res = linprog(np.zeros(8), A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(l, 1) for l in lb], method="highs")
    if res.status == 0: surv.append((sorted(ev), m4))
print("surviving type patterns:", len(surv))
for ev, m4 in surv: print("  m4 =", m4, " (d, adj x0):", ev)
