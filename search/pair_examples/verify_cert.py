# Usage: python3 search/pair_examples/verify_cert.py search/pair_examples/ghz_10_11_29.json   (exact, pure Python)
# Independent exact verification of a certificate theta(complement H) = 3 (pure Python, Fractions only).
# Checks: H triangle-free; contexts independent (so chi(H) <= 3 and theta(Hbar) <= 3);
# B (from the certificate) is supported on diag + E(H), B >= 0 (exact LDL^T on the compression to
# K = {x : equal context sums}), <J,B> = 3 tr B > 0  =>  theta(Hbar) >= 3.  Also: all B_ii > 0 (all events
# have positive probability c_i = 3 B_ii / tr B), and rank B = n - 2.
import json, sys, itertools
from fractions import Fraction
d = json.load(open(sys.argv[1])); A = d["adjacency"]; ctx = d["context"]; n = len(A)
E = [tuple(e) for e in d["edges"]]; y = [Fraction(v) for v in d["edge_values"]]
assert all(A[i][j] == A[j][i] for i in range(n) for j in range(n)) and all(A[i][i] == 0 for i in range(n))
assert sorted(E) == sorted((i, j) for i in range(n) for j in range(i+1, n) if A[i][j])
assert all(ctx[i] != ctx[j] for (i, j) in E), "context not independent"
nb = [set(j for j in range(n) if A[i][j]) for i in range(n)]
assert not any(nb[i] & nb[j] for (i, j) in E), "triangle"
B = [[Fraction(0)]*n for _ in range(n)]
for (i, j), v in zip(E, y): B[i][j] = B[j][i] = v
for i in range(n):
    sums = [sum((B[i][j] for j in nb[i] if ctx[j] == k), Fraction(0)) for k in range(3) if k != ctx[i]]
    assert sums[0] == sums[1], "balance"
    B[i][i] = sums[0]
tr = sum(B[i][i] for i in range(n)); tot = sum(sum(r) for r in B)
assert tot == 3*tr and tr > 0
assert all(B[i][i] > 0 for i in range(n))
# compression to K: basis x^(i) = e_i - e_{p(ctx i)} for i not a chosen representative, plus e_{p0}+e_{p1}+e_{p2}
rep = [min(i for i in range(n) if ctx[i] == k) for k in range(3)]
basis = []
for i in range(n):
    if i not in rep: v = [0]*n; v[i] = 1; v[rep[ctx[i]]] = -1; basis.append(v)
v = [0]*n
for r in rep: v[r] = 1
basis.append(v)
assert len(basis) == n - 2
def Bx(x): return [sum((B[i][j]*x[j] for j in range(n) if x[j]), Fraction(0)) for i in range(n)]
BU = [Bx(b) for b in basis]
X = [[sum((a[i]*bu[i] for i in range(n) if a[i]), Fraction(0)) for bu in BU] for a in basis]
# exact LDL^T: X positive definite iff all pivots > 0
m = len(X); M = [row[:] for row in X]; piv = []
for k in range(m):
    p = M[k][k]; piv.append(p)
    if p <= 0: break
    for i in range(k+1, m):
        f = M[i][k]/p
        if f:
            for j in range(k+1, m): M[i][j] -= f*M[k][j]
ok = len(piv) == m and all(p > 0 for p in piv)
print("n=%d edges=%d triangle-free, contexts independent, sizes %s" % (n, len(E), [ctx.count(k) for k in range(3)]))
print("<J,B> = 3 tr B exactly; all diagonal entries > 0; compression to K positive definite:", ok)
print("smallest pivot / tr B = %.3e" % float(min(piv)/tr))
print("THEOREM: theta(complement H) = 3 exactly" if ok else "FAILED")
