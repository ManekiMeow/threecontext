"""Referee: exact check of the counting part of R6-FAR(b), including the edge case r = 10 (R = X), and an exhaustive version of the GOOD8 LP.
(1) Claimed: m(R) > (r-1)/9 "also for R = X", hence 8(r-1)(s-1) + 9(r+s-2) < 81.  For R = X, m(R) = 1 = (r-1)/9: equality, not strict.
    True feasibility of (r, s) in two 10-event contexts without rigid events: inf m(R) = (r-1)/9 (not attained for r <= 9, attained for r = 10)."""
from fractions import Fraction as F
import itertools, numpy as np
from scipy.optimize import linprog
def feasible(r, s):
    a, b = F(r-1, 9), F(s-1, 9); v = 8*a*b + a + b          # infimum of 8 m_R m_S + m_R + m_S, attained only if r = s = 10
    return v < 1 or (v == 1 and r == 10 and s == 10)
claimed = lambda r, s: 8*(r-1)*(s-1) + 9*(r+s-2) < 81
print("strictness for R = X: m(X) = 1, (r-1)/9 =", F(9, 9), "-> 'm(R) > (r-1)/9' is false at r = 10")
print("count formula agrees with exact feasibility for all 1 <= r, s <= 10:", all(feasible(r, s) == claimed(r, s) for r in range(1, 11) for s in range(1, 11)))
print("largest s per r:", {r: max([s for s in range(1, 11) if claimed(r, s)], default=0) for r in range(1, 11)})
# (2) LP over ALL isomorphism classes of graphs on 6 vertices
n = 6; EE = list(itertools.combinations(range(n), 2)); idx = {e: i for i, e in enumerate(EE)}
perms = [[idx[tuple(sorted((p[a], p[b])))] for a, b in EE] for p in itertools.permutations(range(n))]
seen = set(); classes = []
for mask in range(1 << 15):
    if mask in seen: continue
    bits = [i for i in range(15) if mask >> i & 1]; orb = {sum(1 << p[i] for i in bits) for p in perms}; seen |= orb; classes.append(mask)
def lp(es):
    S = set(es); A = []; b = []
    def add(T, v): r = np.zeros(n); r[list(T)] = -1; A.append(r); b.append(-v)
    for e in es: add(e, .4)
    for v in range(n):
        for x, y in itertools.combinations([w for w in range(n) if tuple(sorted((v, w))) in S], 2): add((v, x, y), .6)
    for T in itertools.combinations(range(n), 3):
        if all(e in S for e in itertools.combinations(T, 2)): add(T, .75)
    return linprog(np.ones(n), A_ub=np.array(A), b_ub=np.array(b), bounds=[(0, None)]*n).fun
t3 = []; ns = []; bad = 0
for mask in classes[1:]:
    es = [EE[i] for i in range(15) if mask >> i & 1]
    tau = next(k for k in range(n) if any(all(a in T or b in T for a, b in es) for T in itertools.combinations(range(n), k))); v = lp(es)
    if tau >= 3: t3.append(v)
    if tau >= 2: ns.append(v)
print("isomorphism classes:", len(classes), " with cover number >= 3:", len(t3), " min total u: %.6f" % min(t3), "; cover number >= 2 (not a star):", len(ns), " min total u: %.6f" % min(ns))
