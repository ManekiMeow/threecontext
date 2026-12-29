"""Degree-variance test.  For a context A, x in the other contexts with weight c_x and A-degree d_x:
 S1 = sum_x c_x d_x = sum_a (f_Y(a)+f_Z(a)),  S2 = sum_x c_x d_x(d_x-1) = 2 sum_{a<b} mu_ab (common-neighbour mass).
 Cauchy-Schwarz: S1^2 <= (sum_x c_x)(S1 + S2) = 2(S1 + S2).  Also per other context separately (sum c = 1)."""
from flib import *
for nm, R in all_examples():
    Adj, G = adjacency(R)
    for a in range(3):
        A = R.I[a]; others = [k for k in range(3) if k != a]
        tot = []
        for k in others:
            X = R.I[k]; d = Adj[np.ix_(A, X)].sum(0); cx = R.c[X]
            S1 = (cx * d).sum(); S2 = (cx * d * (d - 1)).sum()
            tot.append((S1, S2))
            print("%-9s A=%d(%2d) other %d(%2d): S1=%.4f S2=%.4f  E[d]=%.3f E[d^2]=%.3f var=%.4f  degs %s" % (
                nm, a, len(A), k, len(X), S1, S2, S1, S1 + S2, S1 + S2 - S1 ** 2, np.bincount(d)))
        S1 = tot[0][0] + tot[1][0]; S2 = tot[0][1] + tot[1][1]
        print("      combined: S1=%.4f S2=%.4f  2(S1+S2)-S1^2 = %.4f ;  ideal rigid-approx S1=%.3f S2=%.3f" % (
            S1, S2, 2 * (S1 + S2) - S1 ** 2, len(A) * 2 / 3, len(A) * (len(A) - 1) / 6))
