"""Reconstruct the projected simplex inequalities and verify both integer expansions."""

import gzip
import json
from itertools import product
from math import lcm

import seven_labels
from audit_across import conditions, linear, normalize
from audit_companion_star import contacts
from audit_five import expand, unique
from six_companion_star import system as star


def reconstruct(k, h):
    cells = {(True, False): k, (False, True): 2, (False, False): 5 - k}
    sizes, table = contacts(cells, h)
    old = star(k, h, 2, 0)
    checked = conditions(old, sizes, table, order=(10, 11, 10))
    z = seven_labels.system(k, h)
    # Read the positions using the independent contact table.
    root = (3, 4, 5)
    assert sizes[3:6] == [k, 2, 5 - k]
    companion, E, star_pos = 7, 11, 15
    limits = {companion: (k, k), E: (3, 4), star_pos: (2, 2)}
    for y in range(3):
        limits[8 + y] = (2, 3)  # two or three R contacts, plus y
    for b in range(12, 15):
        limits[b] = (1, 3)  # two Y contacts
    for w in range(16, 18):
        limits[w] = (3, 5)  # no Y contacts
    return z, checked, audit_labels(old, z, sizes, table, root, limits)


def audit_labels(old, z, sizes, table, root, limits):
    """Reconstruct a simplex on seven events with each source cell fixed."""
    assert sum(sizes[i] for i in root) == 7
    q = lcm(*(sizes[i] for i in root))
    assert z.autos == old.autos and z.n == sizes
    assert z.pos == old.pos and z.blocks[: len(old.blocks)] == old.blocks
    assert all(z.ids[name] == id_ for name, id_ in old.ids.items())
    new = set(z.ids) - set(old.ids)

    assert set(limits) == {
        t for t in range(len(sizes)) if any(table[t][i] != 0 for i in root)
    }
    masks = {t: [i for i in root if table[t][i] != 0] for t in limits}

    # Reconstruct the inner products using C = seven times the inverse-count
    # weighted small Gram and E = q times the energy of the individual events.
    def bare(t, i, j):
        return old.gram((i, t), (j, t))

    def C(t, i, j):
        names = [(g[t], g[a], g[b]) for g in old.autos for a, b in [(i, j), (j, i)]]
        key = ("label", root, *min(names))
        new.discard(key)
        return linear([(1, bare(t, i, j)), (1, {z.ids[key]: 1})])

    def energy(t, i):
        if sizes[i] == 1:
            return linear([(q, bare(t, i, i))])
        key = ("tr", *min((g[i], g[t]) for g in old.autos))
        return {old.ids[key]: q // sizes[i]}

    representatives = {min(g[t] for g in old.autos) for t in limits}
    for g in old.autos:
        assert all(g[i] == i for i in root)
        assert all(limits[t] == limits[g[t]] for t in limits)

    eq = list(old.eq)
    B = []
    cols = []
    norm = [(6 * q, old.p(i)) for i in root]
    for t, (lo, hi) in limits.items():
        cols.extend((i, t) for i in masks[t])
        if t not in representatives:
            continue
        for sign, d in [(1, hi), (-1, lo)]:
            block = [
                [
                    linear([(sign * d, C(t, i, j)), (-7 * sign, bare(t, i, j))])
                    for j in masks[t]
                ]
                for i in masks[t]
            ]
            if lo == hi:
                eq.extend(x for row in block for x in row)
            else:
                B.append(block)
    assert set(normalize(eq, True)) == set(normalize(z.eq, True))
    for t in sorted(limits):
        block = []
        for i in masks[t]:
            row = []
            norm.append((-7, energy(t, i)))
            for j in masks[t]:
                norm.append((q, C(t, i, j)))
                row.append(
                    linear([(-q, C(t, i, j)), (7, energy(t, i) if i == j else {})])
                )
            block.append(row)
        if t in representatives:
            B.append(block)

    def tensor(a, b):
        if a is None:
            if b is None:
                return linear(norm)
            j, t = b
            return linear(
                (w, form)
                for i in masks[t]
                for w, form in [(q, C(t, i, j)), (-q, bare(t, i, j))]
            )
        if b is None:
            return tensor(None, a)
        i, t = a
        j, r = b
        return linear([(-q, old.gram(a, b))] + ([(q, C(t, i, j))] if r == t else []))

    # All source cells are fixed. Use the same first involution as seven_labels.
    assert all(all(g[i] == i for i in root) for g in old.autos)
    flip = next(
        g
        for g in old.autos
        if any(g[i] != i for i in old.V) and all(g[g[i]] == i for i in old.V)
    )
    sums = [[(1, None)]]
    diffs = []
    for i, t in cols:
        orbit = sorted({g[t] for g in old.autos})
        if t == orbit[0]:
            sums.append([(1, (i, r)) for r in orbit])
        if flip[t] > t:
            diffs.append([(1, (i, t)), (-1, (i, flip[t]))])
    for L in [sums, diffs]:
        B.append(
            [
                [linear((a * b, tensor(u, v)) for a, u in x for b, v in y) for y in L]
                for x in L
            ]
        )
    assert not new
    assert len(old.ids) + len(set(z.ids) - set(old.ids)) == len(z.ids)
    for expected, actual in zip(B, z.blocks[len(old.blocks) :], strict=True):
        assert len(expected) == len(actual)
        for i, j in product(range(len(expected)), repeat=2):
            assert expected[i][j] == linear([(1, actual[i][j])])
    return sum(len(b) ** 2 for b in B)


def main():
    from verify import residual

    if not __debug__:
        raise RuntimeError("Enable assertions")
    with gzip.open(seven_labels.FILE, "rt") as file:
        data = json.load(file, object_pairs_hook=unique)
    values = []
    base = added = 0
    for k, h in [(1, 2), (1, 3), (2, 3)]:
        z, old, extra = reconstruct(k, h)
        base += old
        added += extra
        cert = data.pop(f"{k}-{h}")
        row = expand(z, cert)
        c, v = residual(z, cert)
        assert row == [c] + [v.get(i, 0) for i in range(1, len(row))]
        values.append(c + 10 * sum(map(abs, row[1:])))
    assert not data and max(values) < 0
    print(
        len(values),
        "certificates,",
        base,
        "base column pairs,",
        added,
        "added entries, largest upper bound",
        max(values),
    )


if __name__ == "__main__":
    main()
