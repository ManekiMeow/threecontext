"""joint_list_variance.py:57 and :58 on the full catalogue: 100 times the Gram of all unordered differences of the six
vectors (I-A)(n,m,Bf,Cf,CBf,BCf) of the roots, by my own direct sum over pairs of roots. usage: file first last"""
import sys, time
import numpy as np
sys.argv, args = ["xyz_feed.py", "XYZ", sys.argv[1], "0", "0"], sys.argv[1:]
exec(open("xyz_feed.py").read().split("total = {}")[0])
import joint_list_variance
from itertools import combinations
n0 = len(s.ids); g0, p0 = len(s.blocks), len(s.pos)
joint_list_variance.apply(s); G, P = s.blocks[g0:], s.pos[p0:]; assert len(s.ids) == n0
names = [o for o in sorted(s.views) if o[1] <= o[2]]; print("orders", names, "blocks", len(G), "rows", len(P))
w = np.array([3, 3, 2, 2, 2, 2]); worst = [0, 0]; least = 1e9; cnt = 0
for k, line in enumerate(open(args[0])):
    if not int(args[1]) <= k < int(args[2]): continue
    N = [set() for _ in range(31)]
    for t in line.split():
        i, j = map(int, t.split("-")); N[i].add(j); N[j].add(i)
    N = [frozenset(x) for x in N]; rng = np.random.default_rng(900+k)
    p = core.masses(rng, k % 2 == 1); Gm, gone = core.gram(rng, N, p, 3, 0.05); D = Data(N, p, Gm); facts = feed.observe(D); PRE["facts"] = facts
    V = feed.feed(D, s, base, facts)
    for o, M, row in zip(names, G, P):
        want = np.zeros((6, 6))
        for q in D.orders[o]:
            A, B, C = q; cols = {}
            for i in D.ctx[A]:
                f = D.f(i); b, c = D.P(B, f), D.P(C, f)
                x = [D.S(D.L(i, B)), D.S(D.L(i, C)), b, c, D.P(C, b), D.P(B, c)]
                cols[i] = np.array([v-D.P(A, v) for v in x]).T
            for i, j in combinations(D.ctx[A], 2):
                d = cols[i]-cols[j]; want += 100*(d.conj().T@D.G@d).real/len(D.orders[o])
        got = V.mat(M); sc = 1+abs(want).max()
        worst[0] = max(worst[0], abs(got-want).max()/sc); worst[1] = max(worst[1], abs(V(row)-w@want@w)/sc); cnt += 37
print("joint_list_variance.py:57 / :58 comparisons", cnt, "largest", worst)
