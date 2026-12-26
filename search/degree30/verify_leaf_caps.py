"""Integer bounds on the rows and columns around a singleton."""

import gzip
import json
from pathlib import Path

from model import Form, total
from verify import residual
from verify_four_balanced import Balanced
from verify_four_columns import FourColumns
from verify_four_cap import FourCap
from verify_reverse_limit import ReverseFive, H, J, D, B, endpoint_bound


class Leaf(ReverseFive):
    def allowed(s, t, d):
        return 2 <= sum(d) + int(t in (H, B)) <= 6

    def __init__(s, n, h, marked):
        super().__init__(n=n, h=h, marked=marked)
        Balanced.difference(s)
        Balanced.strengthen(s)
        for types in [(H, J), (D, B)]:
            cols = [(sum(d) + int(t in (H, B)), v[0]) for t in types for d, v in s.table[t].items()]
            s.pos.append(total(k * q for k, q in cols) - 28 * s.one)
            s.pos.append(3 * s.one - total(q for k, q in cols if k == 2))
        for rows in s.rows.values():
            for row in rows:
                for bit in (1, 2):

                    def hits(groups):
                        return total(
                            row["mom"].get((t, m, -1, -1), Form())
                            for t in groups
                            for m in range(4)
                            if m & bit
                        )

                    k = row["r"]
                    s.pos.extend([6 * k - hits([D, B]), 6 * k - hits([H, J])])

    def column(s, t, a, three=False):
        k = 6 - int(t == H)
        b = k - a
        sizes = (a, s.n - a, b, 9 - s.n - b)
        d = tuple(q for q, r in zip((a, 0, b, 0), sizes) if r)
        s.pos.append(FourColumns.common(s, t, d) - s.one)
        FourCap.mixed(s, t, d)
        types = (H, J) if t == D else (D,)
        cp = [
            (u, r, v[0])
            for u in types
            for r, v in s.table[u].items()
            if not any(x and y for x, y in zip(d, r))
        ]
        count = total(q for u, r, q in cp) + int(t == J) * s.one
        s.pos.extend([count - 2 * s.one, 3 * s.one - count])
        for i in s.I:
            if not d[i] and not (i < s.first_r and t == J):
                s.pos.append(total(r[i] * q for u, r, q in cp) - s.N[i] * s.one)
        if t == D and s.h == 7:
            s.pos.append(total(q for u, r, q in cp if u == H) - s.one)
        if three:
            s.eq.append(count - 3 * s.one)

    def row(s, group, bound):
        i = 0 if group == "S" else 1

        def hit(t):
            return total(d[i] * v[0] for d, v in s.table[t].items())

        a, b = hit(H) + hit(J), hit(D) + hit(B)
        s.pos.append(
            {
                "A2": 2 * s.one - a,
                "A6": a - 6 * s.one,
                "B6": b - 6 * s.one,
                "A5": a - 5 * s.one,
                "B5": b - 5 * s.one,
                "H0": (-1) * hit(H),
            }[bound]
        )


class Small(Leaf):
    def allowed(s, t, d):
        if not super().allowed(t, d):
            return False
        if t in (J, D) and sum(d) == 6:
            return False
        return not (t == H and sum(d) == 5 and d[0] + d[1] == 0)

    def __init__(s, tag):
        super().__init__(2, 7, "S")

        def hit(t, i):
            return total(d[i] * v[0] for d, v in s.table[t].items())

        s.eq.append(hit(H, 0) - 2 * s.one)
        if tag[0] != "x":
            s.eq.append(hit(H, 1) - int(tag[0]) * s.one)
        if tag[1] != "x":
            s.eq.append(
                total(d[0] * d[1] * v[0] for d, v in s.table[H].items()) - int(tag[1]) * s.one
            )
        for (i, j), rows in s.rows.items():
            for row in rows:
                k = row["r"]
                for bit, g in [(1, i), (2, j)]:

                    def hits(groups):
                        return total(
                            row["mom"].get((t, m, -1, -1), Form())
                            for t in groups
                            for m in range(4)
                            if m & bit
                        )

                    a, b, h = hits([H, J]), hits([D, B]), hits([H])
                    s.pos.extend([5 * k - a, 5 * k - b])
                    if g == 0:
                        s.eq.append(a - 2 * k)
                    if g == 1 and tag[0] != "x":
                        s.eq.append(a - int(tag[0]) * k)
                    if g == 2:
                        s.pos.extend([a - 3 * k, h - k])
                if (i, j) == (0, 1) and tag[1] != "x" and row["flags"][H] != int(tag[1]):
                    s.eq.append(k)


def tests():
    for n, h in [(1, 4), (1, 5), (1, 6), (1, 7), (2, 7)]:

        def col(t, a, three=False):
            s = Leaf(n, h, (a, 6 - int(t == H) - a))
            s.column(t, a, three)
            return s

        prefix = f"svc2{h}" if n == 1 else "svcap"
        for a in range(n + 1):
            yield prefix + "2" + str(a), col(D, a)
        if h <= 5 or n == 2:
            yield prefix + "10", col(J, 0)
        if h != 7 or n == 2:
            yield prefix + "00", col(H, 0)
        if h <= 5:
            yield prefix + "01", col(H, 1)
        if n == 2:
            for a in (1, 2):
                yield f"svcuts0{a}3", col(H, a, True)
        prefix = f"row2{h}" if n == 1 else "rsev"
        for group, codes in [
            ("S", ["A2", "A5", "B6"] if n == 1 else ["A6", "B6"]),
            ("R", ["A2", "A6", "B6"] + (["H0"] if h == 7 else []) + (["B5"] if h == 5 else [])),
        ]:
            for code in codes:
                s = Leaf(n, h, group)
                s.row(group, code)
                yield prefix + group + code, s

    for tag in ("x0", "21", "31", "41", "51"):
        yield "small" + tag, Small(tag)


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name("leaf_caps.json.gz"), "rt") as stream:
        certs = json.load(stream)
    for name, s in tests():
        c, res = residual(s, certs.pop(name))
        cost = sum(abs(res.get(i, 0)) * endpoint_bound(s, v) for v, i in s.ids.items() if i)
        if c + cost >= 0:
            raise ValueError(f"{name} lacks strict separation")
        print(name, len(s.ids), c + cost)
    if certs:
        raise ValueError("unused certificates")
