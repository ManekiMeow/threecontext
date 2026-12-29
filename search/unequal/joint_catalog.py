"""Filter maximal pair profiles, assuming the three contexts cannot be reduced."""

from collections import Counter
from profiles import catalog, sym, CASES


def marks(r):
    o, dest, edge, cells = r
    for i, home in enumerate((0, dest)):
        targets = tuple(j for j in range(3) if j != home)
        degree = tuple(cells[j][i] + cells[j][2] + int(edge and j != 2) for j in targets)
        yield (o[home], *(o[j] for j in targets)), degree


def keep(r, lo, hi):
    o, dest, edge, n = r
    (first, d), (other, h) = marks(r)
    for (a, b, c), (x, y) in ((first, d), (other, h)):
        if a == 10 and (x > b - 2 or y > c - 2):
            return False
        if x == 1 and not lo <= c - y <= hi or y == 1 and not lo <= b - x <= hi:
            return False
    if not dest and o[0] == 10:
        far = not n[1][2] and not n[2][2]
        for j in (1, 2):
            x, y = sorted((d[j - 1], h[j - 1]))
            if n[j][2] > o[j] - 5 or far and y > o[j] - 3:
                return False
            if o[j] == 10 and max(o) == 11 and (x >= 7 or y == 8 and x >= 6):
                return False
    return True


def orbit(r):
    return min(k for k, _, _ in sym(*r))


def prune(rows):
    """Eliminate degrees lacking a required pair in some view.

    For each root degree we need an A partner, a B neighbor and a B
    nonneighbor. The same test applies with B and C interchanged.
    """
    while True:
        present = {(next(marks(r)), r[1] + int(r[2])) for r in rows}

        def valid(o, d):
            a, b, c = o
            return all(
                (name, k) in present for name in ((o, d), ((a, c, b), d[::-1])) for k in range(3)
            )

        new = {r for r in rows if all(valid(o, d) for o, d in marks(r))}
        if rows == new:
            return new
        rows = new


def records(shape, lo, hi):
    return prune({r for r in catalog(shape, lo, hi) if keep(r, lo, hi)})


def stats(rows):
    reps = {orbit(r) for r in rows}
    assert all(k in rows for r in rows for k, _, _ in sym(*r))
    counts = Counter(dest + int(edge) for _, dest, edge, _ in reps)
    return len(rows), len(reps), tuple(counts[i] for i in range(3))


if __name__ == "__main__":
    for shape in CASES:
        for lo, hi in [(2, 4), (1, 5), (2, 5), (1, 6), (2, 6), (1, 12), (2, 12)]:
            print(shape, (lo, hi), stats(records(shape, lo, hi)), flush=True)
