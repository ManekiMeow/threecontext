import sys; sys.path.insert(0, sys.argv[1])
from profiles import catalog, sym
def deg(r):
    o, dest, edge, v = r; e = int(edge)
    if dest == 0: return (0, 0), ({1: v[1][0] + v[1][2], 2: v[2][0] + v[2][2]}, {1: v[1][1] + v[1][2], 2: v[2][1] + v[2][2]})
    return (0, 1), ({1: v[1][0] + e, 2: v[2][0] + v[2][2]}, {0: v[0][1] + e, 2: v[2][1] + v[2][2]})
def new(r):                                                     # Astra's bounds of 28 December for (10,10,11)
    o, dest, edge, v = r; home, d = deg(r); tens = []
    for h, q in zip(home, d):
        for t, k in q.items():
            if o[h] == 10 and k > o[t] - 2: return False         # misses at least two in each opposite context
            if o[h] == 10 and o[t] == 10: tens.append((h, t, k))
    if dest == 0 and o[0] == 10:
        for t in (1, 2):
            if v[t][2] > (5 if o[t] == 10 else 6): return False  # no K_{2,6} / K_{2,7}
        if not v[1][2] and not v[2][2] and any(k > o[t] - 3 for q in d for t, k in q.items()): return False
        for t in (1, 2):
            if o[t] == 10:
                x, y = sorted((d[0][t], d[1][t]))
                if x >= 7 or (y == 8 and x >= 6): return False   # one event of degree 7 or 8, an 8 forces the rest to 5
    return True
leaf = lambda r: any(k == 1 for q in deg(r)[1] for k in q.values())
for shape in ((10, 10, 10), (10, 10, 11)):
    R = catalog(shape); rep = lambda T: sum(r == min(k for k, _, _ in sym(*r)) for r in T)
    F = {r for r in R if new(r)} if shape[2] == 11 else R
    print(shape, 'orbits', rep(R), 'without single-neighbour events', rep([r for r in R if not leaf(r)]), '| with the new bounds', rep(F), 'and without single-neighbour events', rep([r for r in F if not leaf(r)]))
    if shape[2] == 11:
        for k in (6, 5):
            H = [r for r in F if max(x for q in deg(r)[1] for x in q.values()) <= k]; print('  largest degree', k, rep(H), 'without single-neighbour events', rep([r for r in H if not leaf(r)]))
