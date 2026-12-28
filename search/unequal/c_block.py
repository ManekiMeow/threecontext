"""At most one degree-two direction or far pair, and a restriction on equality."""

from collections import Counter
import gzip
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
import sys
from local import verdict
from robust import fan, pair, mass
from unequal import total
from wider import entries

FILE = Path(__file__).with_suffix(".json.gz")
D = 50
T = (3, 3)
U = (3, 4)
V = (4, 3)


def gram(B, C, second=False):
    k = len(B).bit_length()
    s = fan(k, B, C, D)
    g = s.blocks[0]
    start = k + 1
    for size, counts in ((10, B), (11, C)):
        end = start + sum(int(t > 0) for t in counts)
        mass(s, 10 * s.one - total(g[i][i] for i in range(start, end)), size, size - sum(counts), D)
        if size == 11:
            j = start + sum(bool(i) for i in C[:2])
            s.eq.append(g[1][j] + g[2][j] - g[j][j])
            if second:
                j = start + sum(bool(i) for i in C[:11])
                s.eq.append(g[3][j] + g[4][j] - g[j][j])
        start = end
    return s


def four(p, q, size, deg, other, r, t, u, v, common):
    # The first pair shares only the one degree-two event in the eleven.
    o = size - 10
    for i, j in product(range(min(r, u) + 1), range(min(t, v) + 1)):
        a = [0] * 16
        a[3] = o
        for bit, x, y, h, n in (
            (1, r, u, i, p - o),
            (2, t, v, j, q - o),
            (0, deg - r - t, other - u - v, common - i - j, size - p - q + o),
        ):
            a[bit + 12] = h
            a[bit + 4] = x - h
            a[bit + 8] = y - h
            a[bit] = n - x - y + h
        if min(a) >= 0:
            yield tuple(a[1:])


def systems():
    for (d, e, m, n), q in entries():
        if m == n == 0 and (d, e) not in ((T, T), (T, U)):
            yield "far types", pair(q, D, complement=True)
    for x, y in combinations_with_replacement((T, U), 2):
        neigh = {d: [] for d in (T, U, V) if d != V or x == y == T}
        for d in neigh:
            for a, b, j, l in product(
                range(3), range(3), range(min(x[1], d[1])), range(min(y[1], d[1]))
            ):
                r, t = (a, j), (b, l)
                if (x == y and r > t) or (0, 0) in (r, t) or min(r) >= 2 or min(t) >= 2:
                    continue
                B = 3 - a, 3 - b, 0, d[0] - a - b, a, b, 0
                C = x[1] - 1 - j, y[1] - 1 - l, 1, d[1] - j - l, j, l, 0
                if min(*B, *C) < 0 or sum(B) > 10 or sum(C) > 11:
                    continue
                if not (yield "third", gram(B, C)):
                    neigh[d].append((r, t))
                    if x == y and r != t:
                        neigh[d].append((t, r))
        for d, e, h in ((T, T, 0), (T, U, 0), (T, T, 1), (T, U, 1), (U, U, 1), (U, V, 2)):
            if e not in neigh or (h == 1 and (x, y) > (d, e)):
                continue
            for (r, t), (u, v) in product(neigh[d], neigh[e]):
                if x == y and (r, t, u, v) > (t, r, v, u):
                    continue
                if d == e and (r, t) > (u, v):
                    continue
                for B, C in product(
                    *(
                        four(
                            x[i],
                            y[i],
                            10 + i,
                            d[i],
                            e[i],
                            r[i],
                            t[i],
                            u[i],
                            v[i],
                            i if h == 1 else h,
                        )
                        for i in (0, 1)
                    )
                ):
                    if h == 1 and C[11] != 1:
                        # The common c' meets neither of the first two marks.
                        continue
                    if h == 2 and any(
                        b and c and (i & j).bit_count() >= 3
                        for i, b in enumerate(B, 1)
                        for j, c in enumerate(C, 1)
                    ):
                        # This part of the proof assumes S_A=0.
                        continue
                    yield ("far", "second degree two", "34-43")[h], gram(B, C, h == 1)


def run(create=False):
    if create:
        from generate import solve, round_dual

        data = []
    else:
        data = json.loads(gzip.decompress(FILE.read_bytes()))
    counts = Counter()
    i = 0
    it = systems()
    good = None
    while True:
        try:
            kind, s = it.send(good)
        except StopIteration:
            break
        if create:
            ans = solve(s)
            cert = round_dual(s, ans) if ans.z[0] < -1e-8 else None
            if cert is not None and not verdict(s, cert):
                cert = None
            data.append(cert)
        cert = data[i]
        good = cert is not None
        if good:
            if not verdict(s, cert):
                raise ValueError("bad certificate", i)
            counts[kind] += 1
        elif kind != "third":
            raise ValueError("missing certificate", i, kind)
        else:
            counts["open " + kind] += 1
        i += 1
    if i != len(data):
        raise ValueError("unused data")
    print("relative radius 1/%d" % D, dict(counts))
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    run("--generate" in sys.argv)
