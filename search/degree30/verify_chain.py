"""Exclude consecutive singleton arrows between three distinct contexts."""

import gzip
import json
from pathlib import Path

from model import total
from verify import residual
from verify_four_balanced import Balanced
from verify_reverse_limit import ReverseFive, H, J, D, B, endpoint_bound


class Chain(ReverseFive):
    def allowed(s, t, d):
        k = sum(d) + int(t in (H, B))
        if k > 7:
            return False
        if t in (H, J) and k < 3:
            return (t == H and d[0] == 1 and k == 2) if s.in_s else (t == J and d == (0, 1, 0))
        return not (t == D and k == 1)

    def __init__(s, h, k, in_s):
        s.in_s = in_s
        super().__init__(h=h, n=k - 1, marked=(1, 0) if in_s else (0, 1))
        Balanced.difference(s)
        Balanced.strengthen(s)

        def cnt(groups):
            return total(d[0 if in_s else 1] * w[0] for t in groups for d, w in s.table[t].items())

        if in_s:
            y = (1,) + (0,) * (s.k - 1)
            z, t, _, _, G = s.table[H][y]
            s.eq.extend([z - s.one, G[s.k, s.k]])
            s.pos.append(9 * z - 25 * t)
        else:
            s.eq.append(s.table[J][0, 1, 0][0] - s.one)
        u = cnt([H, J])
        v = cnt([D, B] if in_s else [D])
        s.pos.extend(
            [u - 2 * s.one, 3 * s.one - u, v - 3 * s.one, 6 * s.one - v, 8 * s.one - u - v]
        )
        for t in (H, J):
            for d, (z, t0, *_) in s.table[t].items():
                if sum(d) > 1:
                    s.pos.append(25 * t0 - 16 * z)
        for groups in [(H, J), (D, B)]:
            s.pos.append(
                total(
                    (sum(d) + int(t in (H, B))) * w[0]
                    for t in groups
                    for d, w in s.table[t].items()
                )
                - 28 * s.one
            )


def cases():
    for k in (2, 3):
        for h in range(k + 2, 8):
            for where in ("S", "R"):
                yield f"{where}{h}{k}", Chain(h, k, where == "S")


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name("chain.json.gz"), "rt") as stream:
        data = json.load(stream)
    for label, s in cases():
        c, rem = residual(s, data[label])
        err = sum(abs(rem.get(i, 0)) * endpoint_bound(s, k) for k, i in s.ids.items() if i)
        if c + err >= 0:
            raise ValueError(f"{label} lacks strict separation")
        print(label, len(s.ids), len(s.blocks), c + err)
