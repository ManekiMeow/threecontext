"""Check the leaf of reverse degree five between tens at (10,10,11)."""

import gzip
import json
from collections import defaultdict
from itertools import combinations_with_replacement, product
from pathlib import Path

from unequal import Bank, Form, System, total  # isort: skip
from verify import residual
from verify_four_balanced import Balanced
from verify_reverse_limit import (
    B,
    D,
    H,
    J,
    K,
    ReverseFive,
    U,
    X,
    Y,
    Z,
    gram,
    inner,
    zero,
)

DATA = Path(__file__).with_name("tt_leaf.json.gz")


class Leaf(ReverseFive):
    """Use the pair and column construction of exclusion 51 with an eleven.

    middle, profile, ineq adapt the corresponding methods to the degree
    and mass bounds of TT_LEAF.md. Use only two groups S,R for every h.
    """

    def __init__(s, h):
        System.__init__(s)
        assert h in (6, 7, 8)
        s.n = 4
        s.h = h
        s.N = (4, 5)
        s.first_r = 1
        s.pq = None
        s.k = 2
        s.I = range(s.k)
        s.M = (h, 11 - h, 9, 1)
        s.table = [s.middle(t) for t in range(4)]
        s.mom, s.rows = {}, {}
        for i, j in [(0, 1), (0, 0), (1, 1)]:
            s.whole(i, j)
        s.aggregate()
        s.col()
        s.ineq()
        s.bes()
        Balanced.difference(s)
        Balanced.strengthen(s)
        if h == 8:
            s.pos.append(900 * s.G[1][1] - 27 * s.G[0][0])
        Bank.dedup(s)

    def middle(s, t):
        """For each column: counts, masses, projections of x or b and group sums."""
        table = {}
        for d in product(*(range(v + 1) for v in s.N)):
            if not s.allowed(t, d):
                continue
            if not 1 <= sum(d) + int(t in (H, B)) <= (9 if t in (H, J) else 7):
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
                    mass if t in (H, J) else 1000 * mass - 243 * num,
                    num - total(e) - g[s.k, s.k],
                ]
            )
            if t == J:
                s.pos.append(num - g[s.k + 1, s.k + 1])
            degree = sum(d) + int(t in (H, B))
            if degree == 1:
                s.pos.append(9 * num - 25 * mass)
            if degree == 2:
                s.pos.append(14 * num - 15 * mass)
            table[d] = num, mass, w, e, g
        s.eq.append(total(row[0] for row in table.values()) - s.M[t] * s.one)
        return table

    def profile(s, i, j, flags):
        """One Gram sum, on x,b,y,z and the cells in each context.

        Masks 1,2 are private to y,z and mask 3 sees both. Values X,Y,Z,U
        refer to the vectors of x,y,z,b projected onto the given cell.
        K always denotes the sum of the vectors in a cell.
        """

        def var(*key):
            return s.var("p", i, j, flags, *key)

        r = var("r")
        t = [9 * r, var("tx"), var("ty"), var("tz")]
        s.pos.extend(
            [
                r,
                1000 * t[X] - 243 * r,
                9 * r - 25 * t[X],
                r - t[Y],
                r - t[Z],
                total(t[1:]) - 2 * r,
            ]
        )
        # Four roots, up to 12 indices each in H and J, four in {b},
        # seven in D (the empty mask is omitted).
        g = [[zero] * 39 for _ in range(39)]

        def put(a, b, v):
            g[a][b] = g[b][a] = v

        for a in range(4):
            put(0, a, t[a])
            put(a, a, t[a])
        cells = {}
        mom = {}
        size = 4
        for T in (B, H, J, D):
            for mask in range(4):
                if T == J and (
                    (i < s.first_r and mask & 1) or (j < s.first_r and mask & 2)
                ):
                    continue
                if T == B and mask != int(i < s.first_r) + 2 * int(j < s.first_r):
                    continue
                if T != B and not flags[T] and mask == 3:
                    continue
                hits = (
                    ([X] if T in (H, B) else [U] if T == J else [])
                    + ([Y] if mask & 1 else [])
                    + ([Z] if mask & 2 else [])
                )
                if T == D and not mask:
                    continue
                cols = {}
                for a in [K] + hits:
                    cols[a] = size
                    size += 1
                cells[T, mask] = cols
                if T == B:
                    num = r
                else:
                    num = var("n", T, mask)
                if mask == 3 and T != B:
                    s.pos.append(num - flags[T] * r)
                mom[T, mask, -1, -1] = num
                for a, b in combinations_with_replacement(sorted(cols), 2):
                    q = var("g", T, mask, a, b)
                    put(cols[a], cols[b], q)
                    mom[T, mask, a, b] = q
                mass = g[cols[K]][cols[K]]
                s.pos.extend(
                    [
                        num - mass,
                        mass - num + (2 if T in (H, J) else 1) * r,
                        mass if T in (H, J) else 1000 * mass - 243 * num,
                    ]
                )
                for a, col in cols.items():
                    put(0, col, g[cols[K]][col])
                    for u in [X, Y, Z]:
                        put(u, col, g[cols[u]][col] if u in cols else zero)
                if T == B:
                    bvec = cols[K]
                    t.append(mass)
                elif T == J:
                    for col in cols.values():
                        put(bvec, col, g[cols[U]][col])
        for (u, m1), p in cells.items():
            if u not in (H, J):
                continue
            for (v, m2), q in cells.items():
                if v == B and u == J:
                    for a, b in product(p, q):
                        if b != K:
                            put(p[a], q[b], var("w", p[a], q[b]))
                if v != D or m1 & m2:
                    continue
                for a, b in product(p, q):
                    put(p[a], q[b], var("w", p[a], q[b]))

        def by(T, k, mask=0):
            return [
                c[k]
                for (t1, m), c in cells.items()
                if T == t1 and k in c and m & mask == mask
            ]

        def q(T, mask, idx):
            return mom.get((T, mask, idx, idx), zero)

        def cnt(T, cond):
            return total(q(T, m, -1) for m in range(4) if cond(m))

        for T in range(3):
            mass = total(q(T, m, 0) for m in range(4))
            count = cnt(T, lambda m: True)
            if T != D:
                s.eq.append(count - s.M[T] * r)
                s.pos.append(mass - (s.M[T] - 2) * r)
            else:
                s.pos.extend(
                    [
                        s.M[T] * r - count,
                        (s.M[T] * r - count) - (9 * r - t[U] - mass),
                        9 * r - t[U] - mass,
                    ]
                )
        # row degrees and private cells
        for l, v in enumerate((i, j)):
            bit = 1 << l
            for group in [(H, J), (B, D)]:
                d = total(cnt(T, lambda m, bit=bit: m & bit) for T in group)
                s.pos.append(d - (2 if H in group else 3) * r)
                if B in group and not v:
                    s.pos.append(d - 4 * r)
                s.pos.append(total(q(T, bit, -1) for T in group) - r)
                s.pos.append(8 * r - d)
                if H in group:
                    if v < s.first_r:
                        s.pos.append((s.h - 1) * r - d)
                    else:
                        s.pos.append(cnt(J, lambda m, bit=bit: m & bit) - r)
        for a in [X, Y, Z, U]:
            for group in [(H, J)] + ([] if a == U else [(D, B)]):
                s.eq.append(total(g[0][q] for T in group for q in by(T, a)) - t[a])
        drop = by(J, K)[0]
        for a in range(size):
            s.eq.append(total(g[a][b] for b in by(H, K) + by(J, K)) - g[a][0])
        # B_Psi and omitted D00 are implicit. Fixed and individual labels
        fixed = [[0], [X], [bvec], by(H, K), by(H, X), by(J, U), by(B, X)]

        def root(k):
            bit = 1 << (k - Y)
            return [[k]] + [
                by(T, a, bit)
                for T, a in [
                    (H, K),
                    (H, k),
                    (H, X),
                    (J, K),
                    (J, k),
                    (J, U),
                    (D, K),
                    (D, k),
                    (B, k),
                ]
            ]

        roots = root(Y)
        keep = {"f": fixed, "y": roots, "z": root(Z)}

        def entry(a, b):
            return inner(g, keep[a[0]][a[1]], keep[b[0]][b[1]])

        active = [k for k in range(size) if k != drop]
        s.blocks.append(gram(active, lambda a, b: g[a][b]))
        return {
            "r": r,
            "t": t,
            "entry": entry,
            "fixed": fixed,
            "roots": roots,
            "mom": mom,
            "flags": flags,
            "cells": cells,
        }

    def ineq(s):
        """Additional degree, defect and mass inequalities."""
        for (i, j), rows in s.rows.items():
            for row in rows:
                t, r = row["t"], row["r"]
                mom = row["mom"]

                def q(T, m, k=-1, mom=mom):
                    return mom.get((T, m, k, k), zero)

                # stronger disjoint pair
                if not any(row["flags"]) and j >= s.first_r:
                    s.pos.extend(9 * r - 9 * t[a] - t[b] for a, b in [(Y, Z), (Z, Y)])
                # two residual B supports see at least four, neither can contain the other
                s.pos.append(total(q(D, m) for m in range(1, 4)) - 4 * r)
                # each row has total degree ≤ 10
                for bit in (1, 2):
                    s.pos.append(
                        10 * r
                        - total(q(T, m) for T in range(4) for m in range(4) if m & bit)
                    )
        # At most two of the nine rows have degree two on the A side.
        degree_H = total(
            sum(d) * row[0] for T in (H, J) for d, row in s.table[T].items()
        )
        s.pos.append(degree_H - 25 * s.one)
        # Sector inequality, using the lower bound on neighbouring mass.
        for T, tab in enumerate(s.table):
            for d, (z, t, w, e, g) in tab.items():
                k = sum(d)
                # Nonleaf rows have total deficit ≤ .36, or use the leaf too.
                l = 25 * k - (0 if T in (H, B) else 9)
                if l > 75:
                    s.pos.append(l * (225 - l) * z - 25 * (225 + 3 * l) * t)


def check(s, cert):
    c, r = residual(s, cert)
    error = 180 * sum(map(abs, r.values()))
    if c + error >= 0:
        raise ValueError("no strict separation")
    print(
        f"h={s.h} | {len(s.ids)} variables | {len(s.blocks)} blocks | {c} + {error} < 0"
    )


def main():
    with gzip.open(DATA, "rt") as raw:
        certs = json.load(raw)
    for h in (6, 7, 8):
        check(Leaf(h), certs[str(h)])


if __name__ == "__main__":
    main()
