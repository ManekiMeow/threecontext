"""Referee: Frobenius-Koenig degree bounds behind HALL, on all rlz realizations: for every pair (l,m) compute the
maximum matching nu(l,m) of the pair support; then for every event x of the third context the zero block
N_l(x) x N_m(x) must satisfy |N_l(x)| + |N_m(x)| <= |l| + |m| - nu(l,m)  (Koenig: vertex cover >= matching)."""
import sys; sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round4/verify-twoten')
from ref_checks import *
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
bad = 0
for R in realizations():
    A = adj(R); msg = []
    for (l, m) in itertools.combinations(range(3), 2):
        k = 3 - l - m
        Bm = csr_matrix(A[np.ix_(R.I[l], R.I[m])].astype(int))
        mt = maximum_bipartite_matching(Bm, perm_type='column'); nu = int((mt >= 0).sum())
        worst = max(int(A[x, R.I[l]].sum() + A[x, R.I[m]].sum()) - (len(R.I[l]) + len(R.I[m]) - nu) for x in R.I[k])
        bad += worst > 0
        msg.append("(%d,%d) nu=%d/%d max excess %d" % (l, m, nu, min(len(R.I[l]), len(R.I[m])), worst))
    print("%-44s %s" % (R.name, " | ".join(msg)))
print("violations:", bad)
