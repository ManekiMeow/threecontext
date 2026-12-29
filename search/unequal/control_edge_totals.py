"""Direct integer checks of all edge-total marks and their weighted Grams."""

from collections import Counter
from itertools import permutations
from math import lcm

import joint_edge_totals as test
from control import asymmetric_h33, h33, psd_rank, refined_h33
from control_full import instance


def physical(data, o):
    e, g = data.E, data.G
    den = g[-1][-1]
    scale = lcm(data.L, den)
    for order in permutations(range(3)):
        if tuple(data.sizes[j] for j in order) != o:
            continue
        ctx = tuple(set(data.C[k]) for k in order)
        edges = {
            k: sum(len(e[i] & ctx[y]) for i in ctx[x]) for k in test.DIRECTIONS for x, y in (k,)
        }
        a, b, c = ctx
        for i in a:
            d = len(e[i] & b), len(e[i] & c)
            t = 10 * g[i][i]
            vals = [scale * den, scale * t, (scale // den) * t**2]
            for group in (b, c):
                vals.append(10 * scale * sum(g[j][j] for j in e[i] & group))
            for group in (b, c):
                vals.append(10 * sum(g[i][j] ** 2 * (scale // g[j][j]) for j in e[i] & group))
            yield d, edges, vals


def check(sizes, gram):
    data, s, values = instance(sizes, gram)
    den = data.G[-1][-1] * lcm(data.L, data.G[-1][-1]) * len(s.aut)

    def ev(form):
        return sum(values[j] * c for j, c in form.items())

    s.eq, s.blocks, s.pos = [], [], []
    test.apply(s)
    assert all(ev(row) == 0 for row in s.eq)
    comparisons = 0
    for o, v in s.views.items():
        ref = Counter()
        atoms = set()
        for d, e, vals in physical(data, o):
            atoms.add(tuple(e[k] for k in test.DIRECTIONS))
            for i, t in enumerate(vals):
                ref[d, None, i] += t
                for k, count in e.items():
                    ref[d, k, i] += t * count
        for d in sorted({p.degree() for p in v.rows(0)}):
            base, edges, eq = test._collect(s, o, d)
            assert all(ev(row) == 0 for row in eq)
            for k, row in {None: base, **edges}.items():
                for j, f in enumerate(row):
                    assert den * o[0] * ev(f) == values[0] * ref[d, k, j]
                    comparisons += 1
            test._positive(s, o, d, base)
            # Exercise both permutations of the three edge totals. Use actual
            # H33 inventories here, without any bounds specific to two tens.
            test._condition(s, o, d, base, edges, atoms, "full")
            swapped = {(z, x, y) for x, y, z in atoms}
            test._condition(s, (11, *o[1:]), d, base, edges, swapped, "full")
    assert len(s.ids) == len(values)
    assert all(ev(row) == 0 for row in s.eq)
    assert all(ev(row) >= 0 for row in s.pos)
    for block in s.blocks:
        psd_rank([[ev(row) for row in line] for line in block])
    print(sizes, "marks", comparisons, "PSD", len(s.blocks), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active.")
    for case in h33, asymmetric_h33, refined_h33:
        check(*case())
