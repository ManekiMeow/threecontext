"""Exact controls for size-dependent GHZ constraints, with physical context labels."""

from itertools import permutations
from control import (
    asymmetric_h33,
    assignment,
    h33,
    observe,
    psd_rank,
    refined_h33,
    second_projections,
)
from unequal import build
import joint_density
import joint_middle
import joint_counts


def assignment_joint_density(s, data, values):
    """Compute each added coordinate from ordered physical events at scale values[0]."""
    g, c, e = data.G, data.C, data.E
    denominator = g[-1][-1]
    for name, idx in s.ids.items():
        if name[0] != "joint":
            continue
        _, kind, key = name
        o = key[0]
        if kind not in ("square", "half_product", "half_second"):
            continue
        terms = 0
        for perm in permutations(range(3)):
            if tuple(data.sizes[j] for j in perm) != o:
                continue
            A, B, C = (c[j] for j in perm)
            for i in A:
                d = len(e[i].intersection(B)), len(e[i].intersection(C))
                if kind == "half_second":
                    if d == key[1]:
                        assert values[0] * 50 * g[i][i] ** 2 % denominator**2 == 0
                        terms += values[0] * 50 * g[i][i] ** 2 // denominator**2
                    continue
                for j in B:
                    if j not in e[i]:
                        continue
                    h = len(e[j].intersection(A)), len(e[j].intersection(C))
                    counts = ((0, h[0] - 1, 0), (d[0] - 1, 0, 0), (d[1], h[1], 0))
                    if counts != key[-1]:
                        continue
                    if kind == "square":
                        num, den = g[i][j] ** 2, g[i][i] * g[j][j]
                    else:
                        num, den = 50 * g[i][i] * g[j][j], denominator**2
                    assert values[0] * num % den == 0
                    terms += values[0] * num // den
        n = len(s.aut) * o[0] * (1 if kind == "half_second" else o[1])
        assert terms % n == 0
        values[idx] = terms // n


def verify(s, values):
    assert set(values) == set(range(len(s.ids)))

    def ev(row):
        return sum(values[j] * c for j, c in row.items())

    for i, row in enumerate(s.eq):
        assert ev(row) == 0, ("eq", i, ev(row))
    for i, row in enumerate(s.pos):
        assert ev(row) >= 0, ("pos", i, ev(row))
    for i, block in enumerate(s.blocks):
        matrix = [[ev(row) for row in line] for line in block]
        try:
            psd_rank(matrix)
        except AssertionError as error:
            raise AssertionError(("block", i, len(block))) from error
    print(
        s.context_sizes,
        "variables",
        len(s.ids),
        "eq",
        len(s.eq),
        "pos",
        len(s.pos),
        "PSD",
        len(s.blocks),
        flush=True,
    )


def check(sizes, gram):
    named, orders, records = observe(sizes, gram)
    data = named.data
    s = build(sizes, records, twice=True, star=True)
    matrices = second_projections(data, orders, s)
    values, _ = assignment(named, orders, s, matrices)
    values = {i: x * data.G[-1][-1] ** 2 for i, x in values.items()}
    joint_density.apply(s)
    joint_middle.apply(s)
    joint_counts.apply(s, minimal=False)
    assignment_joint_density(s, data, values)
    verify(s, values)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active.")
    for case in h33, asymmetric_h33, refined_h33:
        check(*case())
