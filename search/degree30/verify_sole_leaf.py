"""Further bounds on columns incident to a context with a singleton."""

import gzip
import json
from pathlib import Path

from model import Form, total
from verify import residual
from verify_four_balanced import Balanced
from verify_four_columns import FourColumns
from verify_four_cap import FourCap
from verify_reverse_limit import ReverseFive, H, J, D, B, endpoint_bound, zero
from verify_leaf_caps import Leaf
from verify_three_six import ThreeSix


class Tighter(Leaf):
    def allowed(s, t, d):
        if not super().allowed(t, d):
            return False
        if t == D and sum(d) > 5:
            return False
        if t == H and s.h == 6 and sum(d) == 5 and not d[0]:
            return False
        return True

    def __init__(s, h, t, a, three=True):
        super().__init__(1, h, (a, 6 - int(t == H) - a))
        for (i, j), rows in s.rows.items():
            for row in rows:
                for bit, g in [(1, i), (2, j)]:

                    def hits(groups):
                        return total(
                            row["mom"].get((u, m, -1, -1), Form())
                            for u in groups
                            for m in range(4)
                            if m & bit
                        )

                    k = row["r"]
                    a1, b = hits([H, J]), hits([D, B])
                    s.pos.extend([(4 if g < s.first_r else 5) * k - a1, a1 - 3 * k, 5 * k - b])
                    if h == 7:
                        s.pos.append(hits([H]) - k)
        s.column(t, a, three)


class Only(ReverseFive):
    def allowed(s, t, d):
        k = sum(d)
        if t == B:
            return k == 2
        if k + int(t == H) < 3:
            return False
        if s.h == 6:
            if k > 5 - int(t == H) or (t == D and k == 5 and sum(d[: s.first_r]) < 2):
                return False
        elif k > 5:
            return False
        return True

    def __init__(s, h, marked=None):
        super().__init__(n=2, h=h, marked=marked)
        Balanced.difference(s)
        Balanced.strengthen(s)
        if h == 6:
            ThreeSix.row_bounds(s)
            ThreeSix.final_bounds(s)
        for (i, j), rows in s.rows.items():
            for row in rows:
                for bit, g in [(1, i), (2, j)]:
                    k = row["r"]

                    def hits(groups):
                        return total(
                            row["mom"].get((t, m, -1, -1), zero)
                            for t in groups
                            for m in range(4)
                            if m & bit
                        )

                    a, b = hits([H, J]), hits([D, B])
                    s.pos.extend([a - 3 * k, 6 * k - b, 6 * k - a, 9 * k - a - b])
                    if g < s.first_r:
                        s.pos.extend([5 * k - a, 5 * k - b])

    count = ThreeSix.count


class Only5(Only):
    def __init__(s, h, t, a):
        k = 5 - int(t == H)
        b = k - a
        super().__init__(h, marked=(a, b))
        sizes = (a, 2 - a, b, 7 - b)
        d = tuple(q for q, r in zip((a, 0, b, 0), sizes) if r)
        if h == 7:
            for (i, j), rows in s.rows.items():
                for row in rows:
                    for bit, g in [(1, i), (2, j)]:

                        def hit(t):
                            return total(
                                row["mom"].get((t, m, -1, -1), zero) for m in range(4) if m & bit
                            )

                        s.pos.extend(
                            [
                                5 * row["r"] - hit(D) - hit(B),
                                5 * row["r"] - hit(H) - hit(J),
                                hit(H) - row["r"],
                            ]
                        )
        s.pos.append(FourColumns.common(s, t, d) - s.one)
        FourCap.mixed(s, t, d)
        types = (H, J) if t == D else (D,)
        cp = [
            (T, r, v[0])
            for T in types
            for r, v in s.table[T].items()
            if not any(x and y for x, y in zip(d, r))
        ]
        count = total(n for T, r, n in cp) + int(t == J) * s.one
        s.pos.extend([count - 3 * s.one, 4 * s.one - count])
        for i in s.I:
            if not d[i] and not (i < s.first_r and t == J):
                s.pos.append(total(r[i] * n for T, r, n in cp) - s.N[i] * s.one)
        if t == D and h == 7:
            s.pos.append(total(n for T, r, n in cp if T == H) - s.one)


def tests():
    for tag in ("610", "710", "601", "700", "701"):
        yield "tighter" + tag, Tighter(*map(int, tag))
    for tag in ("610", "622", "601", "600", "602", "710", "700", "720", "722", "721"):
        yield "only5" + tag, Only5(*map(int, tag))


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name("sole_leaf.json.gz"), "rt") as stream:
        certs = json.load(stream)
    for name, s in tests():
        c, res = residual(s, certs.pop(name))
        cost = sum(abs(res.get(i, 0)) * endpoint_bound(s, v) for v, i in s.ids.items() if i)
        if c + cost >= 0:
            raise ValueError(f"{name} lacks strict separation")
        print(name, len(s.ids), c + cost)
    if certs:
        raise ValueError("unused certificates")
