# Referee check for R3-DEG1 / DEG1-COUNT (independent of the attack scripts).
# (1) on every edge x~y (x in X, y in Y, all ordered context pairs) of all 21 test realizations:
#     edge formula <g_x|E|g_y> = <g_x|g_y>/2 - (3/2)s_x s_y, and BOTH Cauchy-Schwarz forms
#     (b-form) |<g_x|g_y> - 3 s_x s_y| <= sqrt(1-c_x) sqrt(1-9c_y),  (c-form) <= sqrt(1-9c_x) sqrt(1-c_y);
# (2) the degree-one specialisations as functions: max of f(c) = c(1-9c)/(1-3c)^2 on (0,1/9] (exact, sympy),
#     c/(1-c) <= 1/24 <=> c <= 1/25, (1-3c)^2 + 9c(1-c) = 1 + 3c;
# (3) cross-degree statistics (number of events of cross degree one, positive ones).
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import warnings; warnings.filterwarnings("ignore")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np, sympy as sp
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases

c, t = sp.symbols('c t', positive=True)
f = c * (1 - 9 * c) / (1 - 3 * c) ** 2
crit = sp.solve(sp.diff(f, c), c)
print("f'(c)=0 at", crit, " f there =", [sp.nsimplify(f.subs(c, r)) for r in crit], " f(1/9) =", f.subs(c, sp.Rational(1, 9)))
print("(1-3c)^2+9c(1-c) - (1+3c) =", sp.expand((1 - 3 * c) ** 2 + 9 * c * (1 - c) - (1 + 3 * c)))
print("solve c/(1-c) = 1/24:", sp.solve(sp.Eq(c / (1 - c), sp.Rational(1, 24)), c))
print("25/16, 50/16, 75/16 =", 25 / 16, 50 / 16, 75 / 16)

tot = 0
for R in base_realizations() + extra_realizations() + split_realizations():
    R = fix_phases(R)
    G = R.V.conj().T @ R.V
    s = (R.V.conj().T @ R.psi); assert np.abs(s.imag).max() < 1e-12
    s = s.real; cc = s ** 2
    adj = np.abs(G) > 1e-9; np.fill_diagonal(adj, False)
    wb = wc = -9; ef = 0; deg1 = 0; neq = 0
    for k in range(3):
        for l in range(3):
            if k == l: continue
            for x in R.I[k]:
                Ny = [y for y in R.I[l] if adj[x, y]]
                if len(Ny) == 1 and cc[x] > 1e-12: deg1 += 1
                for y in Ny:
                    e = R.V[:, x].conj() @ R.E @ R.V[:, y] - (G[x, y] / 2 - 1.5 * s[x] * s[y])
                    ef = max(ef, abs(e))
                    lhs = abs(G[x, y] - 3 * s[x] * s[y])
                    wb = max(wb, lhs - np.sqrt(max(0, 1 - cc[x])) * np.sqrt(max(0, 1 - 9 * cc[y])))
                    wc = max(wc, lhs - np.sqrt(max(0, 1 - 9 * cc[x])) * np.sqrt(max(0, 1 - cc[y])))
                    neq += 1
    tot += neq
    print("%-44s d=%2d edges %4d  edge-formula err %.1e  max(b-form) %+.2e  max(c-form) %+.2e  #pos cross-deg-1 %d"
          % (R.name[:44], R.D, neq, ef, wb, wc, deg1))
print("total directed edges checked:", tot)
