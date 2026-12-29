"""Single neighbors from a ten at (10,10,11). See LEAF_WIDTH.md."""

import argparse
import gzip
import json
from collections import defaultdict
from itertools import combinations_with_replacement, product
from pathlib import Path

from tt_leaf import (
    B, D, H, J, K, Balanced, Bank, Form, Leaf, System, gram, residual, total,
)

DATA = Path(__file__).with_suffix(".json.gz")
TESTS = [(11, 4, 6), (11, 4, 7)] + [
    (m, 3, h) for m in (10, 11) for h in (5, 6)
]


class Width(Leaf):
    def __init__(s, m, n, h):
        System.__init__(s)
        s.m = m
        s.n = n
        s.h = h
        s.N = (n, 9 - n)
        s.first_r = 1
        s.pq = None
        s.k = 2
        s.I = range(s.k)
        s.M = (h, 21 - m - h, m - 1, 1)
        s.table = [s.middle(t) for t in range(4)]
        s.mom, s.rows = {}, {}
        for i, j in [(0, 1), (0, 0), (1, 1)]:
            if i != j or s.N[i] > 1:
                s.whole(i, j)
        s.aggregate()
        s.col()
        s.ineq()
        s.bes()
        Balanced.difference(s)
        Balanced.strengthen(s)
        Bank.dedup(s)
        s.pos.append(35 * s.G[1][1] - s.G[0][0])

    def eleven(s, t):
        return (t in (H, J)) == (s.m == 10)

    def middle(s, t):
        """For each column: counts, masses, projections of x or b and group sums."""
        table = {}
        for d in product(*(range(v + 1) for v in s.N)):
            if not s.allowed(t, d):
                continue
            if not 1 <= sum(d) + int(t in (H, B)) <= (9 if s.eleven(t) else 7):
                continue
            if t == J and any(d[: s.first_r]):
                continue
            if t == B and d != s.N[: s.first_r] + (0,) * (s.k - s.first_r):
                continue

            def var(*key, d=d):
                return s.var("m", t, d, *key)

            num = s.one if t == B else var("count")
            # The final two indices are x,b.
            groups = (
                [a for a in s.I if d[a]]
                + ([s.k] if t in (H, B) else [])
                + ([s.k + 1] if t == J else [])
            )
            g = defaultdict(Form)
            for i, j in combinations_with_replacement(groups, 2):
                g[i, j] = g[j, i] = var(i, j)
            s.blocks.append(gram(groups, lambda a, b, g=g: g[a, b]))
            w = [total(g[i, j] for j in range(s.k + 1)) for i in range(s.k + 2)]
            mass = total(w[: s.k + 1])
            e = [g[i, i] if d[i] < 2 else var("energy", i) for i in s.I]
            for i in s.I:
                if d[i] >= 2:
                    s.pos.append(d[i] * e[i] - g[i, i])
            s.pos.extend(
                [
                    num - mass,
                    mass if s.eleven(t) else 1000 * mass - 243 * num,
                    num - total(e) - g[s.k, s.k],
                ]
            )
            if t == J:
                s.pos.append(num - g[s.k + 1, s.k + 1])
            degree = sum(d) + int(t in (H, B))
            if degree == 1:
                s.pos.append(9 * num - 25 * mass)
            if degree == 2:
                s.pos.append(45 * num - 53 * mass)
            table[d] = num, mass, w, e, g
        s.eq.append(total(row[0] for row in table.values()) - s.M[t] * s.one)
        return table

    def profile(s, i, j, flags):
        # The vectors, variables and equation lists are exactly those of
        # tt_leaf. Only the following scalar inequalities must be changed.
        start = len(s.pos)
        row = super().profile(i, j, flags)
        r, mom = row["r"], row["mom"]

        def replace(old, new):
            index = s.pos.index(old, start)
            s.pos[index] = new

        if s.m == 11:
            # H,J now make up a ten. D,{b} now make up the eleven.
            for t, mask in row["cells"]:
                count = mom[t, mask, -1, -1]
                mass = mom[t, mask, K, K]
                if t in (D, B):
                    replace(mass - count + r, mass - count + 2 * r)
                    replace(1000 * mass - 243 * count, mass)
                else:
                    replace(mass - count + 2 * r, mass - count + r)
                    replace(mass, 1000 * mass - 243 * count)
            for t in (H, J):
                mass = total(mom[t, k, K, K] for k in range(4) if (t, k) in row["cells"])
                replace(mass - (s.M[t] - 2) * r, mass - (s.M[t] - 1) * r)
        if s.n < 4:
            # Do not impose degree at least four in B on members of S.
            # Degree at least three is already present for every nonleaf.
            for side, part in enumerate((i, j)):
                if part == 0:
                    degree = total(
                        mom[t, k, -1, -1] for t, k in row["cells"]
                        if t in (B, D) and (k & (1 << side))
                    )
                    replace(degree - 4 * r, Form())
        return row


def verify(s, cert):
    c, r = residual(s, cert)
    error = 530 * sum(map(abs, r.values()))
    if c + error >= 0:
        raise ValueError("no strict separation")
    print(f"({s.m},{s.n},{s.h}) | {len(s.ids)} variables | {c} + {error} < 0")


def generate(s):
    import copy
    import joint_solve as js

    dual = js.solve(s, {}, eps=1e-8, shift=True, reg=2e-9, maxiter=28)
    cert = js.round_dual(s, dual, 10**12, target=False)
    c, r = residual(s, cert)
    if c + 530 * sum(map(abs, r.values())) < 0:
        return cert

    # Polish in coordinates divided by 53 so the box of radius 10 used
    # inside joint_solve.polish corresponds to radius 530 here.
    def scale(row):
        return Form((k, v if k == 0 else 53*v) for k, v in row.items())

    tmp = copy.copy(s)
    tmp.eq = [scale(row) for row in s.eq]
    tmp.pos = [scale(row) for row in s.pos]
    tmp.blocks = [[[scale(x) for x in line] for line in block] for block in s.blocks]
    js.polish(tmp, {}, dual)
    return js.round_dual(s, dual, 10**12, target=False)


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    regenerate = parser.parse_args().generate
    certs = {} if regenerate else json.loads(gzip.decompress(DATA.read_bytes()))
    for test in TESTS:
        s = Width(*test)
        label = str(test)
        if regenerate:
            certs[label] = generate(s)
        verify(s, certs[label])
    if regenerate:
        DATA.write_bytes(gzip.compress(json.dumps(certs, separators=(",", ":")).encode(),
                                       mtime=0))


if __name__ == "__main__":
    main()
