"""No singleton in each direction of a pair of ten-event contexts in (10,10,10)."""

import gzip
import json
from pathlib import Path

from model import total
from verify import residual
from verify_four_balanced import Balanced
from verify_reverse_limit import ReverseFive, H, J, D, B, endpoint_bound


class ReverseThree(ReverseFive):
    def allowed(s, t, d):
        return sum(d) + int(t in (H, B)) <= 7

    def __init__(s, h, marked=None):
        super().__init__(h=h, n=2, marked=marked)
        Balanced.difference(s)
        Balanced.strengthen(s)


class InS(ReverseThree):
    def __init__(s, h):
        super().__init__(h)
        for groups in [(H, J), (D, B)]:
            s.pos.append(
                total(
                    (sum(d) + int(t in (H, B))) * w[0]
                    for t in groups
                    for d, w in s.table[t].items()
                )
                - 28 * s.one
            )

        def bad(t, d):
            if t == J:
                return h == 5 and sum(d) == 1
            if t == D:
                return sum(d) == 1 and (h == 5 or d[0] == 1)
            return False

        s.pos.append(
            total(w[0] for t, T in enumerate(s.table) for d, w in T.items() if bad(t, d)) - s.one
        )


class InR(ReverseThree):
    def allowed(s, t, d):
        if t == D and sum(d) < 3:
            return d == (0, 1, 0)
        return super().allowed(t, d)

    def __init__(s, h):
        super().__init__(h, (0, 1))

        def count(groups):
            return total(d[1] * w[0] for t in groups for d, w in s.table[t].items())

        s.eq.extend([count([D]) - 3 * s.one, s.table[D][0, 1, 0][0] - s.one])
        u = count([H, J])
        s.pos.extend([u - 3 * s.one, 5 * s.one - u])
        for t in (D, B):
            for d, (z, t0, *_) in s.table[t].items():
                if sum(d) > 1:
                    s.pos.append(25 * t0 - 16 * z)
        for t in (H, J):
            for d, (z, *_) in s.table[t].items():
                if sum(d) > 1:
                    s.pos.append(z)


def cases():
    for h in (5, 6, 7):
        yield f"S{h}", InS(h)
    for h in (6, 7):
        yield f"R{h}", InR(h)


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name("opposed.json.gz"), "rt") as source:
        data = json.load(source)
    for tag, s in cases():
        c, rem = residual(s, data[tag])
        error = sum(abs(rem.get(i, 0)) * endpoint_bound(s, k) for k, i in s.ids.items() if i)
        if c + error >= 0:
            raise ValueError(f"{tag} has no separation")
        print(tag, len(s.ids), len(s.blocks), c + error)
