"""Cross-check integer lists and both weights on synthetic marked roots."""

from collections import Counter
from itertools import combinations_with_replacement, product
from joint_degree_lists import patterns, tally
from joint_inventory import CLASSES, inventories
from control_inventory import swap
from unequal import Bank, Form


def direct(x, atoms):
    """Select multisets of actual classes rather than splitting the degrees."""
    a, b = sorted({0, 1, 2} - {x})
    out = set()
    for atom in atoms:
        for n in (atom, swap(atom)):

            def select(y, d):
                for row in combinations_with_replacement(range(4 * y, 4 * y + 4), d):
                    if all(k <= n[i] for i, k in Counter(row).items()):
                        yield row

            for i, (side, (d, e)) in enumerate(CLASSES):
                if side != x or n[i] == 0:
                    continue
                for l, r in product(select(a, d), select(b, e)):
                    c = Counter((i, *l, *r))
                    out.add(tuple(c[j] for j in range(12)))
    return sorted(out)


def check(x, atoms):
    rows = direct(x, atoms)
    assert rows == patterns(x, atoms)
    s = Bank((10, 10, 11))
    count = Counter()
    mass = Counter()
    # Synthetic t_i with common denominator 12 and nonnegative deficits.
    t = [7 + (k % 7) for k in range(len(rows))]
    for k, row in enumerate(rows):
        cols = [i for i, n in enumerate(row) for _ in range(n)]
        for i, j in product(cols, repeat=2):
            count[i, j] += 12
            mass[i, j] += t[k]
    H, G = {}, {}
    a = s.context_sizes[x]
    for i, j in product(range(12), repeat=2):
        u, v = CLASSES[i], CLASSES[j]
        H[(u, 0), (v, 0)] = Form({0: a * count[i, j]})
        G[(u, x), (v, x)] = Form({0: a * mass[i, j]})
    tally(s, x, atoms, H, G, [(1, 0), (0, 1), (10, -9)])
    values = {0: 1}
    for k, row in enumerate(rows):
        for weight, z in [((1, 0), 12), ((0, 1), t[k]), ((10, -9), 120 - 9 * t[k])]:
            values[s.ids["degree_list", x, weight, row]] = z
    assert len(s.ids) == len(values)

    def val(row):
        return sum(c * values[j] for j, c in row.items())

    assert all(val(row) == 0 for row in s.eq)
    assert all(val(row) >= 0 for row in s.pos)
    print(x, len(rows), "count vectors", len(s.eq), "equalities")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    atoms = [n for n in inventories(qmin=13, qmax=14) if not n[11]]
    for x in (0, 2):
        check(x, atoms)
