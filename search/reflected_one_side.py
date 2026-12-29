"""One-sided cubic, four-cycle present. Imports the exact SOC checker."""
from itertools import combinations, combinations_with_replacement, product
from math import comb

from reflected_shapes import System


def meet(d, e):
    """Degree-d and degree-e events cannot have identical neighbourhoods."""
    return min(d, e) - (d == e)


def profiles_a(p):
    for d in p:
        choices = [combinations_with_replacement(range(meet(d, e)+1), n-(e == d))
                   for e, n in p.items()]
        for parts in product(*choices):
            if sum(map(sum, parts)) != 2*d:
                continue
            g = [(-1, d, 1)]
            for e, part in zip(p, parts):
                g += [(m, e, part.count(m)) for m in sorted(set(part))]
            r = sum(comb(m, 2)*n for m, _, n in g[1:])
            cols = {}
            for indices in combinations_with_replacement(range(len(g)), 3):
                c = tuple(indices.count(i) for i in range(len(g)))
                if any(x > n or (x and ((c[0] and m == 0) or (not c[0] and m == e)))
                       for x, (m, e, n) in zip(c, g)):
                    continue
                t = tuple(sorted(g[i][1] for i in indices))
                sig = tuple(sorted((g[i][1], g[i][0]) for i in indices if i))
                cols[c] = t, sig
            yield d, g, r, cols


def profiles_b(p):
    for t in combinations_with_replacement(p, 3):
        if any(t.count(e) > n for e, n in p.items()):
            continue
        pairs = list(combinations(range(3), 2))
        choices = [range(meet(t[i], t[j])) for i, j in pairs]
        seen = set()
        for rep in product(*choices):
            # For three positions, permutations of the edges of a triangle
            # preserving both endpoint colours come from relabelling.
            key = tuple(sorted((t[i], t[j], k) for (i, j), k in zip(pairs, rep)))
            if key in seen:
                continue
            seen.add(key)
            h = {ij: n for ij, n in zip(pairs, rep) if n}
            for k in range(3):
                h[k,] = t[k]-1-sum(n for ij, n in zip(pairs, rep) if k in ij)
            h[()] = 9-sum(h.values())
            if min(h.values()) < 0:
                continue
            h = {s:n for s, n in h.items() if n}
            g = [(-1, 3, 1)] + [(len(s), 3, n) for s, n in h.items()]
            cols = {}
            for k, d in enumerate(t):
                c = (1,) + tuple(n if k in s else 0 for s, n in h.items())
                sig = tuple(sorted((e, 1+sum(n for s, n in h.items() if k in s and i in s))
                                   for i, e in enumerate(t) if i != k))
                cols[c] = d, sig
            for d in p:
                if t.count(d) == p[d]:
                    continue
                for indices in combinations_with_replacement(range(1, len(g)), d):
                    c = tuple(indices.count(i) for i in range(len(g)))
                    if any(x > n for x, (_, _, n) in zip(c, g)):
                        continue
                    m = [sum(x for x, s in zip(c[1:], h) if k in s) for k in range(3)]
                    if any(x > meet(d, e) for x, e in zip(m, t)):
                        continue
                    cols[c] = d, tuple(sorted(zip(t, m)))
            yield t, g, sum(rep), cols


def extra_counts(sys, side, w, marked, groups, counts, r, limit):
    """Ordered pairs among non-root events, counting by intersection size."""
    eq, pos = sys.eq, sys.pos
    eq['marked cycles', side][w] = r*(2*marked-1)
    pos['max cycles', w][w] = 2*(limit-r)
    pos['min cycles', w][w] = 2*(r-1)
    d0 = groups[0][1]
    for i, (m, d, n) in enumerate(groups[1:], 1):
        eq['marked pairs', side, d0, d, m][w] += n*(marked-1)
        eq['marked pairs', side, d, d0, m][w] += n*marked
        for j, (t, e, k) in enumerate(groups[i:], i):
            total = n*(k-(i == j))
            if not total:
                continue
            eq['pairs', w, i, j][w] = -total
            for u, c in counts.items():
                eq['multiplicity', w, i, j][u] = -c[i]*(c[j]-(i == j))
            for l in range(max(0, m+t-d0), meet(d, e)+1):
                # Variable is one tenth of a count, hence at most 64.8.
                z = sys.var()
                pos['positive', z][z] = 1
                eq['pairs', w, i, j][z] = 10
                eq['multiplicity', w, i, j][z] = 10*l
                cycles = (10 if i == j else 20)*comb(l, 2)
                pos['max cycles', w][z] = -cycles
                pos['min cycles', w][z] = cycles
                eq['marked cycles', side][z] = cycles*marked
                orders = [(d, e, m, t)]
                if i != j:
                    orders.append((e, d, t, m))
                for x, y, a, b in orders:
                    eq['marked pairs', side, x, y, l][z] += 10*marked
                    eq['triple', side, d0, x, y, a, b, l][z] += 10
                    eq['triple', side, x, d0, y, a, l, b][z] -= 10


def problem(p, extra):
    sys = System()
    eq, pos = sys.eq, sys.pos
    limit = sum(comb(e, 2)*n for e, n in p.items())//2
    for side, source in enumerate([profiles_a, profiles_b]):
        eq['total', side][0] = -9
        eq['marked', side][0] = -1
        pos['cycles lower', side][0] = -2
        pos['cycles upper', side][0] = 2*limit
        for root, groups, r, cols in source(p):
            n, mark = sys.var(), sys.var()
            eq['total', side][n] = eq['marked', side][mark] = 1
            pos['mark', mark][mark] = 1
            for w in (n, mark):
                pos['cycles lower', side][w] = r
                pos['cycles upper', side][w] = -r
                eq['equal cycles'][w] = r*(1-2*side)
            if not side:
                a, b = {1:(9,25), 2:(14,15)}.get(root, (1,1))
                pos['cap', root][n] = -b
                pos['cap', root][0] = a*p[root]
                eq['degree A', root][0] = -p[root]
                eq['degree A', root][n] = eq['degree A', root][mark] = 1
                pos['sum', 1, 3][n] = root
            else:
                for d in p:
                    eq['incidences', d][0] = -d*p[d]
                    eq['incidences', d][n] = eq['incidences', d][mark] = root.count(d)
                    pos['sum', 0, d][n] = root.count(d)
            pos['single', 1-side, root][n] = 1
            eq['flow', n][n] = -1
            eq['incident flow', n][n] = 1
            flux = [{} for _ in groups]
            for marked, w in enumerate((n, mark)):
                counts = {}
                eq['columns', w][w] = -10
                for i, (m, d, num) in enumerate(groups):
                    eq['degree', w, i][w] = -d*num
                    if m > 0:
                        eq['joint', w, i][w] = -m*num
                    if m >= 0:
                        d0 = groups[0][1]
                        eq['pair', side, d0, d, m][w] += num
                        eq['pair', side, d, d0, m][w] -= num
                if side:
                    for label in p:
                        eq['column label', w, label][w] = -p[label]
                for c, (label, sig) in cols.items():
                    u = sys.var()
                    counts[u] = c
                    eq['columns', w][u] = 1
                    if side:
                        eq['column label', w, label][u] = 1
                    d, t = (label, root) if side else (root, label)
                    eq['counts', d, t, c[0], sig][u] = 1-2*side
                    if marked:
                        pos['marked shape', u][u] = 1
                    else:
                        z, e = sys.var(), sys.var()
                        eq['flow', n][z] = 1
                        eq['incident flow', n][z] = c[0]
                        eq['match', d, t, c[0], sig][z] = 1-2*side
                        pos['single', side, label][e] = -1
                        sys.energy(u, 1, {z:1}, e)
                    for i, (m, _, _) in enumerate(groups):
                        if not marked:
                            flux[i][z] = c[i]
                        eq['degree', w, i][u] = c[i]
                        if m > 0:
                            eq['joint', w, i][u] = c[i]*c[0]
                if extra:
                    extra_counts(sys, side, w, marked, groups, counts, r, limit)
                elif not marked:
                    for i, (_, d, num) in enumerate(groups[1:], 1):
                        for j, (_, e, k) in enumerate(groups[i:], i):
                            row = pos['pair cap', w, i, j]
                            row[w] = num*(k-(i == j))*meet(d, e)
                            for u, c in counts.items():
                                row[u] = -c[i]*(c[j]-(i == j))
            for i, (_, d, num) in enumerate(groups):
                e = sys.var()
                pos['sum', side, d][e] = -1
                sys.energy(n, num, flux[i], e)
    return sys


if __name__ == '__main__':
    for leaves in (0, 1):
        for i in range(1-leaves, 6-2*leaves):
            counts = (leaves, i, 10-2*i-3*leaves, i+2*leaves)
            p = {d:n for d, n in enumerate(counts, 1) if n}
            print(counts, problem(p, not leaves and i <= 3).certify(), '< 0', flush=True)
