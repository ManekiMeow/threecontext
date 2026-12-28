"""One far pair at most in each ten and a restriction on double pairs."""

import gzip
import json
import sys
from collections import Counter
from itertools import combinations_with_replacement, product
from pathlib import Path

from local import verdict
from robust import fan, mass
from unequal import total

FILE = Path(__file__).with_suffix(".json.gz")
D = 50
T = (3, 3)
U = (3, 4)
V = (4, 3)


def gram(B, C):
    k = len(B).bit_length()
    s = fan(k, B, C, D)
    g = s.blocks[0]
    start = k + 1
    for size, counts in ((10, B), (11, C)):
        end = start + sum(int(t > 0) for t in counts)
        mass(
            s,
            10 * s.one - total(g[i][i] for i in range(start, end)),
            size,
            size - sum(counts),
            D,
        )
        start = end
    return s


def thirds(e, f):
    # x,y are far of types T,e. Third mark z has type f.
    # r,t record its common counts with x,y across the two targets.
    for a, b, c, d in product(range(3), range(3), range(3), range(min(e[1], f[1]))):
        r, t = (a, b), (c, d)
        if (0, 0) in (r, t) or (e == T and r > t):
            continue
        B, C = (
            (3 - i, u - j, 0, v - i - j, i, j, 0)
            for i, j, u, v in zip(r, t, e, f, strict=True)
        )
        if min(*B, *C) >= 0 and sum(B) <= 10 and sum(C) <= 11:
            yield r, t, B, C


def four(size, deg, other, r, t, u, v, common, m):
    # Split the target into the two disjoint lists and the outside.
    for i, j in product(range(min(r, u) + 1), range(min(t, v) + 1)):
        q = [0] * 16
        for bit, a, b, h, n in (
            (1, r, u, i, 3),
            (2, t, v, j, m),
            (0, deg - r - t, other - u - v, common - i - j, size - 3 - m),
        ):
            q[bit + 12] = h
            q[bit + 4] = a - h
            q[bit + 8] = b - h
            q[bit] = n - a - b + h
        if min(q) >= 0:
            yield tuple(q[1:])


def systems():
    for d, e in combinations_with_replacement((T, U, (3, 5), V, (4, 4)), 2):
        if (d, e) not in ((T, T), (T, U)):
            yield "far", gram((d[0], e[0], 0), (d[1], e[1], 0))
    for e in T, U:
        live = {t: [] for t in (T, U, V)}
        for f, profiles in live.items():
            for r, t, B, C in thirds(e, f):
                kind = "shared double" if e == U and f == V and t == (2, 2) else "third"
                if not (yield kind, gram(B, C)):
                    profiles.append((r, t))
                    if e == T and r != t:
                        profiles.append((t, r))
        for f, g, h in ((T, T, 0), (T, U, 0), (U, V, 2)):
            if e == U and g == T:
                continue  # put T,T first when there is such a far pair
            for (r, t), (u, v) in product(live[f], live[g]):
                if e == T and (r, t, u, v) > (t, r, v, u):
                    continue
                if f == g and (r, t) > (u, v):
                    continue
                for B, C in product(
                    *(
                        four(10 + i, f[i], g[i], r[i], t[i], u[i], v[i], h, e[i])
                        for i in (0, 1)
                    )
                ):
                    if (
                        h == 2
                        and e == T
                        and any(B[k - 1] and C[k - 1] for k in (13, 14))
                    ):
                        continue  # the double has its required witness
                    yield "second far" if h == 0 else "34-43", gram(B, C)


def run(create=False):
    if create:
        from generate import round_dual, solve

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
    print(f"relative radius 1/{D}", dict(counts))
    if create:
        FILE.write_bytes(
            gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    run("--generate" in sys.argv)
