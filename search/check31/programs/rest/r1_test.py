"""R1, second part.
 (a) my relation generator (r1_own.System) against explicit data: equations vanish and inequalities equal the direct
     expression on formal data (random graph of the case XYZ, exact pattern of the marks), signs on a positive example;
 (b) search for counterexamples of the two counting inequalities among bipartite 10+10 graphs that satisfy exactly the
     four facts used (distinct lists, no K33, five lists not inside five columns, at most one inclusion per side);
 (c) the two rows of joint_squares.py, produced by the real program on the real catalogues X, Y, XY, evaluated with exact
     fractions on maximal triangle-free graphs of these cases and compared with a direct count of pairs.
"""
import copy, random, sys, time
from fractions import Fraction as Q
from itertools import combinations
import numpy as np
sys.dont_write_bytecode = True
import r1_own
T0 = time.time()

# ------------------------------------------------------------------------------------------------------ (a)
sys.path.insert(0, "../rows/types")
import evalstate as ev
import graph_types as gt
rng = np.random.default_rng(5)
lines = [x for x in open("../rows/types/graphs_XYZ.txt").read().split("\n") if x]
worst = 0; n_e = n_p = 0
for t in range(12):
    _, N = gt.read(lines[rng.integers(len(lines))])
    p, G0 = ev.weights(N, rng)
    D = ev.Data(N, p, G0)
    k = 2 + t % 2
    marks = [int(x) for x in rng.choice(10, k, replace=False)]
    rest = [i for i in range(10) if i not in marks]
    mask = lambda b: sum(1 << i for i, x in enumerate(marks) if x in N[b])
    B = {}; C = {}
    for b in ev.CTX[1]: B.setdefault(mask(b), []).append(b)
    for c in ev.CTX[2]: C.setdefault(mask(c), []).append(c)
    s = r1_own.rows_system(k, {m: len(v) for m, v in B.items()}, {m: len(v) for m, v in C.items()}, (1, 7, (0, 1)))
    member = [[[x] for x in marks] + [rest], [B[m] for m in B], [C[m] for m in C]]
    vec = np.zeros((s.n, 31))
    vec[0] = D.summed(ev.CTX[0])
    for (name, i) in s.idx.items():
        if name[0] == "psi": continue
        q, g, w = name
        f = D.summed(member[q][g])
        vec[i] = f if w == "f" else D.P[w] @ f
    G = vec @ G0 @ vec.T
    G[0, :] = [1.0 if i == 0 else D.dot(vec[i], vec[0]) for i in range(s.n)]; G[:, 0] = G[0, :]
    for E in s.E:
        worst = max(worst, abs((np.array(E) * G).sum())); n_e += 1
    # direct values of the inequalities, in the order of generation
    want = []
    for q in range(3):
        for g in range(len(member[q])):
            want.append(2 * (len(member[q][g]) - 9 * p[member[q][g]].sum()))
        y, z = [w for w in range(3) if w != q]
        for m in range(1, len(member[q]) + 1):
            for S in combinations(range(len(member[q])), m):
                L = [x for g in S for x in member[q][g]]
                if len(L) == 1: continue
                v = D.summed(L)
                want.append(2 * ((len(L) - 1) * D.dot(v, v) - 8 * D.dot(D.P[y] @ v, D.P[z] @ v)))
    want.append(2 * (7 * (p[marks[0]] + p[marks[1]]) - 1))
    assert len(want) == len(s.P)
    for M, x in zip(s.P, want):
        worst = max(worst, abs((np.array(M) * G).sum() - x)); n_p += 1
    # the same for the block system (one cell for the third context)
    s = r1_own.block([len(B.get(m, [])) for m in range(8)] if k == 3 else [0] * 7 + [3], False) if k == 3 else None
    if s:
        member = [[[x] for x in marks] + [rest], [B[m] for m in range(8) if m in B], [list(ev.CTX[2])]]
        vec = np.zeros((s.n, 31)); vec[0] = D.summed(ev.CTX[0])
        for (name, i) in s.idx.items():
            if name[0] != "psi":
                q, g, w = name
                f = D.summed(member[q][g]); vec[i] = f if w == "f" else D.P[w] @ f
        G = vec @ G0 @ vec.T
        G[0, :] = [1.0 if i == 0 else D.dot(vec[i], vec[0]) for i in range(s.n)]; G[:, 0] = G[0, :]
        for E in s.E:
            worst = max(worst, abs((np.array(E) * G).sum())); n_e += 1
print("(a) relations on formal data:", n_e, "equations,", n_p, "inequalities compared, largest deviation %.1e" % worst, flush=True)
assert worst < 1e-10

# ------------------------------------------------------------------------------------------------------ (b)
random.seed(3)


def score(R):
    """R = ten row masks.  Returns (number of violations of the four facts, 3N2-N3, N2+L2-3L3, N3, L3)."""
    C = [sum(1 << i for i in range(10) if R[i] >> j & 1) for j in range(10)]
    bad = 0
    N2 = N3 = L2 = L3 = 0
    for S in (R, C):
        inc = 0
        for x, y in combinations(S, 2):
            m = (x & y).bit_count()
            a, b = x.bit_count(), y.bit_count()
            if m == min(a, b): inc += 1
            if x == y: bad += 5
            if m == 2: N2 += 1; L2 += 3 in (a, b)
            elif m == 3: N3 += 1; L3 += 3 in (a, b)
        bad += max(0, inc - 1)
        for x, y, z in combinations(S, 3):
            if (x & y & z).bit_count() >= 3: bad += 1
        for q in combinations(S, 5):
            if (q[0] | q[1] | q[2] | q[3] | q[4]).bit_count() <= 5: bad += 1
        bad += sum(abs(x.bit_count() - 3.5) > 1 for x in S)
    return bad, 3 * N2 - N3, N2 + L2 - 3 * L3, N3, L3


def start():
    while True:
        R = []
        for i in range(10):
            R.append(sum(1 << j for j in random.sample(range(10), random.choice((3, 4)))))
        return R


best = [99, 99]; ok = 0; seen3 = seenL = 0
for goal in (1, 2) * 8:
    R = start(); cur = score(R)
    f = lambda v: 6 * v[0] + v[goal] - (0.2 * v[3] if goal == 1 else 2.0 * v[4])
    for step in range(1700):
        T = 2.5 * (1 - step / 1700) + 0.05
        S = list(R); i = random.randrange(10); j, l = random.sample(range(10), 2)
        if random.random() < 0.5: S[i] ^= 1 << j
        elif (S[i] >> j ^ S[i] >> l) & 1: S[i] ^= (1 << j) | (1 << l)
        new = score(S)
        if f(new) <= f(cur) or random.random() < np.exp((f(cur) - f(new)) / T): R, cur = S, new
        if cur[0] == 0:
            ok += 1; best = [min(best[0], cur[1]), min(best[1], cur[2])]; seen3 = max(seen3, cur[3]); seenL = max(seenL, cur[4])
            assert cur[1] >= 0 and cur[2] >= 0, R
    if time.time() - T0 > 55: break
print("(b) admissible 10+10 graphs met in the search:", ok, " smallest 3N2-N3:", best[0], " smallest N2+L2-3L3:", best[1], " largest N3, L3:", seen3, seenL, round(time.time() - T0, 1), flush=True)

# ------------------------------------------------------------------------------------------------------ (c)
import joint_five, joint_squares, unequal
A = (10, 10, 11)
for case in ("X", "Y", "XY"):
    s = unequal.build(A, joint_five.records(case))
    c = copy.copy(s); c.pos = []; c.dedup = lambda: None
    joint_squares.apply(c)
    names = {}
    for q in s.views[A].rows(0):
        (i, x), = q.r.items()
        names.setdefault(i, []).append(q)
    num = 0; least = [99, 99]
    for line in [x for x in open(f"../rows/types/graphs_{case}.txt").read().split("\n") if x][::7]:
        _, N = gt.read(line)
        val = {}
        for a, b in ((0, 1), (1, 0)):
            for i in ev.CTX[a]:
                for j in ev.CTX[a]:
                    if i == j: continue
                    cnt = [(0, 0, 0)]
                    for Y in (ev.CTX[b], ev.CTX[2]):
                        u, v = N[i] & set(Y), N[j] & set(Y)
                        cnt.append((len(u - v), len(v - u), len(u & v)))
                    P = s.views[A].pairs[(0, 0), (), tuple(cnt)]
                    (k, x), = P.r.items()
                    val.setdefault(k, {}); val[k][id(P)] = val[k].get(id(P), 0) + Q(1, 180)
        # profiles that share a coordinate (exchange of the two events) have the same frequency
        v = {}
        for k, d in val.items():
            assert len({*d.values()}) == 1 and len(d) == len(names[k]), "symmetric profiles"
            v[k] = next(iter(d.values()))
        rows = [sum((x * v.get(i, 0) for i, x in r.items()), Q(0)) for r in c.pos]
        n2 = n3 = l2 = l3 = 0
        for a, b in ((0, 1), (1, 0)):
            for i, j in combinations(ev.CTX[a], 2):
                u, w = N[i] & set(ev.CTX[b]), N[j] & set(ev.CTX[b])
                assert max(len(u), len(w)) <= 4
                m = len(u & w)
                n2 += m == 2; n3 += m == 3; l2 += m == 2 and 3 in (len(u), len(w)); l3 += m == 3 and 3 in (len(u), len(w))
        assert rows == [3 * n2 - n3, n2 + l2 - 3 * l3], (rows, n2, n3, l2, l3)
        least = [min(least[0], rows[0]), min(least[1], rows[1])]
        num += 1
    print("(c)", case, "rows equal the direct counts exactly on", num, "graphs, smallest values", *least, round(time.time() - T0, 1), flush=True)
