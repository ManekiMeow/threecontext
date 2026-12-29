"""At most one singleton starting in either ten. See OUTGOING_LEAVES.md."""

import argparse
import gzip
import json
from itertools import combinations, product
from pathlib import Path

from seven_shadow import total
from six_from_eleven import Cover
from verify import residual

FILE = Path(__file__).with_suffix(".json.gz")
MODES = ("same", "shared", "chain", "meet", "distinct")


def sizes(mode, n, r, j, u, k, l):
    """The three lists of (marker or mask, multiplicity) pairs."""
    if mode == "same":
        return [
            [("x", 1), (3, k), (1, n-k), (2, r-k), (0, 9-n-r+k)],
            [("b", 1), (0, 9)],
            [("c", 1), (0, 10)],
        ]
    if mode == "shared":
        return [
            [("x", 1), (1, n), (0, 9-n)],
            [("y", 1), (1, r), (0, 9-r)],
            [("b", 1), (0, 10)],
        ]
    if mode in ("chain", "meet"):
        m = int(mode == "meet")
        return [
            [("x", 1), (3, k), (1, n-k), (2, u-1-k+m), (0, 10-n-u+k-m)],
            [("y", 1), ("b", 1), (2, r-m), (0, 8-r+m)],
            [("c", 1), (1, j-m), (0, 10-j+m)],
        ]
    assert mode == "distinct"
    return [
        [("x", 1), (3, k), (1, n-k), (2, u-k), (0, 9-n-u+k)],
        [("y", 1), (3, l), (2, r-l), (1, j-l), (0, 9-r-j+l)],
        [("b", 1), ("c", 1), (0, 9)],
    ]


def profiles(mode):
    """All allowed integer counts, with unused coordinates fixed."""
    def limit(i, m):
        return m - (7 if i == 3 else i + 2)

    for n, r in product(range(1, 4), repeat=2):
        if mode == "same":
            for k in range(min(n, r) + 1):
                yield (n, r, 0, 0, k, 0)
            continue
        if mode == "shared":
            yield (n, r, 3, 3, 0, 0)
            continue
        for j in range(3, limit(n, 10 if mode == "distinct" else 11) + 1):
            for u in range(3, limit(r, 10) + 1):
                for k in range(1 if mode == "meet" else n + 1):
                    for l in range(r + 1 if mode == "distinct" else 1):
                        if mode == "distinct" and (u, n, k) > (j, r, l):
                            continue
                        p = (n, r, j, u, k, l)
                        counts = sizes(mode, *p)
                        assert [sum(t for _, t in J) for J in counts] == [10, 10, 11]
                        if min(t for J in counts for _, t in J) >= 0:
                            yield p


def relation(mode, a, b, v, w):
    """a <= b are context indices. v and w are markers or masks."""
    if a == b:
        return 0
    if mode in ("chain", "meet"):
        m = int(mode == "meet")
        if (a, b) == (0, 1):
            if v == "x":
                return int(w == "b")
            if w == "b":
                return int(bool(v & 1))
            if w == "y":
                return int(not (v & 2))
        if (a, b) == (0, 2):
            if v == "x":
                return 1-m if w == "c" else int(w == 0)
            if w == "c":
                return int(bool(v & 2))
        if (a, b) == (1, 2):
            if v == "b":
                return m if w == "c" else int(w == 1)
            if v == "y":
                return int(w == "c")
            if w == "c":
                return int(bool(v & 2))
    if mode == "shared":
        if b == 1:
            if v == "x":
                return int(w == 0)
            if w == "y":
                return int(v == 0)
        else:
            if isinstance(v, str):
                return int(w == "b")
            if w == "b":
                return v
    if mode == "distinct":
        if b == 1:
            if v == "x":
                return int(w == "y" or not (w & 1))
            if w == "y":
                return int(not (v & 2))
        else:
            if isinstance(v, str):
                return int((v, w) in [("x", "b"), ("y", "c")])
            if w in ("b", "c"):
                return int(bool(v & (1 if w == "b" else 2)))
    if mode == "same":
        if a == 0:
            if v == "x":
                return int(isinstance(w, str))
            if isinstance(w, str):
                return int(bool(v & (1 if w == "b" else 2)))
        if a == 1:
            return 0 if (v, w) == ("b", "c") else None
    # The unmarked groups are incompatible if they share a marker.
    assert type(v) is int and type(w) is int
    return 0 if v & w else None


def system(mode, selected):
    groups, widths, context, tags, counts = [], [], [], [], []
    for a in range(3):
        partitions = [sizes(mode, *p)[a] for p in selected]
        start = len(tags)
        for z in zip(*partitions, strict=True):
            values = tuple(t for _, t in z)
            if max(values):
                tags.append(z[0][0])
                counts.append(values)
                widths.append(max(values))
                context.append(a)
        groups.append(range(start, len(tags)))

    def edge(i, j):
        i, j = sorted((i, j))
        return relation(mode, context[i], context[j], tags[i], tags[j])

    # Trivial symmetry, retaining one principal Gram block.
    o = Cover(widths, groups, edge, [list(range(len(widths)))])
    o.build()
    for t in (["x"] if mode == "same" else ["x", "y"]):
        w = o.p(tags.index(t))
        o.pos.extend([35*w - o.one, o.one - 25*w])

    if mode == "distinct":
        x, y = groups[0].start, groups[1].start
        for index, other in [(2, y), (3, x)]:
            if all(p[index] == 3 for p in selected):
                # If x sees seven (j=3), apply the marked cut to y, and conversely.
                o.pos.append(9000*o.p(other) - 282*o.one - 2250*o.bare(x, y))

    for J in groups:
        a, b = [h for h in range(3) if h != context[J.start]]
        for k in range(2, len(J)):
            for U in combinations(J, k):
                m = max(map(sum, zip(*(counts[i] for i in U), strict=True)))
                if m == sum(widths[i] for i in U):
                    continue
                cross = total(
                    o.gram((i, u), (j, v)) for i in U for j in U
                    for u in o.N[i] for v in o.N[j] if context[u] == a and context[v] == b
                )
                p = total(o.p(i) for i in U)
                o.pos.extend([m*o.one - 9*p, (m-1)*p - 8*cross])
    return o


def check(s, cert):
    c, r = residual(s, cert)
    bound = c + 10*sum(map(abs, r.values()))
    if bound >= 0:
        raise ValueError("no strict separation")
    return bound


def generate(s):
    import joint_solve as js

    dual = js.solve(s, {}, eps=1e-8, shift=True, reg=1e-6, maxiter=24)
    js.polish(s, {}, dual)
    return js.round_dual(s, dual, 10**11, target=False)


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--regenerate", action="store_true")
    regenerate = parser.parse_args().regenerate
    data = json.loads(gzip.decompress(FILE.read_bytes()))
    assert set(data) == set(MODES)
    for mode in MODES:
        counts = list(profiles(mode))
        pending = set(counts)
        worst = None
        for record in data[mode]:
            bounds = record["bounds"]
            selected = [
                p for p in counts
                if all(lo <= v <= hi for v, (lo, hi) in zip(p, bounds, strict=True))
            ]
            assert selected and set(selected) <= pending
            pending.difference_update(selected)
            s = system(mode, selected)
            if regenerate:
                record["cert"] = generate(s)
            gap = check(s, record["cert"])
            worst = max(worst, gap) if worst is not None else gap
        assert not pending
        print(f"{mode}: {len(counts)} count profiles, {len(data[mode])} tests, bound {worst}")
    if regenerate:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(),
                                       mtime=0))


if __name__ == "__main__":
    main()
