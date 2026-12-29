"""Independent integer population checks. No graph or quantum realization is assumed."""

from collections import defaultdict
from itertools import product

from joint_inventory import CLASSES, _couple, inventories
from unequal import Bank


def swap(n):
    return (*n[4:8], *n[:4], n[8], n[10], n[9], n[11])


def direct():
    """Choose class sizes in each ten first and match edge totals in the eleven."""
    options = []
    for y, z, t in product(range(11), range(11), range(4)):
        x = 10 - y - z - t
        if x >= 0 and 2 <= z + t <= 5 and y + t >= 3:
            options.append((x, y, z, t))
    seen = set()
    for a, b in product(options, repeat=2):
        u = a[2] + a[3]
        if b[2] + b[3] != u or a[3] + b[3] > 3:
            continue
        ac, bc = 30 + a[1] + a[3], 30 + b[1] + b[3]
        q = 2 * u + ac + bc - 60
        if ac + bc > 71 or q > 15:
            continue
        for c44 in (0, 1):
            c43 = ac - 33 - c44
            c34 = bc - 33 - c44
            c = (11 - c34 - c43 - c44, c34, c43, c44)
            if min(c) >= 0:
                seen.add((u, q, a + b + c))
    return seen


def check_bounds():
    all_counts = direct()
    for u in (None, 2, 3, 4):
        for lo in range(10, 16):
            for hi in range(lo, 16):
                expected = {n for k, q, n in all_counts if (u is None or k == u) and lo <= q <= hi}
                choices = list(inventories(u=u, qmin=lo, qmax=hi))
                assert len(choices) == len({min(n, swap(n)) for n in expected})
                assert set(choices) | {swap(n) for n in choices} == expected
    return sorted({min(n, swap(n)) for _, _, n in all_counts})


def check_lift(choices, marked):
    # A symbolic population Gram tests the new identities independently of the
    # pair-profile implementation, which is covered by control_full.py.
    s = Bank((10, 10, 11))
    counts = [None] + [(label, 0) for label in CLASSES]
    marks = [(label, 1) for label in CLASSES]
    gram = {(x, y): s.var("gram", x, y) for x in counts for y in counts + marks}
    _couple(s, gram, choices, marked)

    # Invert the sparse rows to evaluate one population at a time.
    rows = s.eq + s.pos
    index = defaultdict(list)
    for k, row in enumerate(rows):
        for j, v in row.items():
            index[j].append((k, v))
    for n in choices:
        # Masses t_i=10p_i with denominator 220. Move a small amount between
        # classes in each context to exercise the orientation of marked terms.
        t = [count * (220 if i < 8 else 200) for i, count in enumerate(n)]
        for side in range(3):
            ks = [k for k in range(side * 4, side * 4 + 4) if n[k]]
            t[ks[0]] -= 3 + side
            t[ks[-1]] += 3 + side
            assert sum(t[4 * side : 4 * side + 4]) == 2200
        terms = [0] * len(rows)

        def add(idx, value, terms=terms):
            assert 0 <= value <= 4400 or idx < 1 + len(gram)
            for k, v in index[idx]:
                terms[k] += v * value

        add(s.ids["inventory", n], 440)
        if marked:
            for j, mass in enumerate(t):
                key = "inventory_mass", n, j
                if key in s.ids:
                    add(s.ids[key], 2 * mass)
        for pop, m in ((n, t), (swap(n), swap(t))):
            vals = dict(zip(counts, (1, *pop), strict=True))
            for (x, y), form in gram.items():
                yval = 220 * vals[y] if y in vals else m[marks.index(y)]
                add(next(iter(form)), vals[x] * yval)
        assert not any(terms[: len(s.eq)])
        assert min(terms[len(s.eq) :]) >= 0
    print(
        "marked",
        marked,
        "orbits",
        len(choices),
        "eq",
        len(s.eq),
        "pos",
        len(s.pos),
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active.")
    for marked in (False, True):
        check_lift(check_bounds(), marked)
