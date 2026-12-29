"""Check the exact exclusion of a singleton leading to a (3,5) event."""
import gzip
import json
from pathlib import Path

from model import total
from verify import residual
from verify_four_balanced import Balanced
from verify_reverse_limit import ReverseFive, H, J, D, B, endpoint_bound


# The second component counts neighbours in S and R, excluding x.
CUTS = [(D, 1), (J, 1), (H, 1), (J, 7), (D, 7), (H, 6), (J, 6),
        (H, 5), (D, 5), (J, 5), (H, 2), (D, 2), (J, 2)]


class ThreeFive(ReverseFive):
    """Two rows in S, seven in R, five columns each in H and J."""

    def __init__(s, stage):
        s.stage = stage
        super().__init__(n=2, h=5)
        Balanced.difference(s)
        Balanced.strengthen(s)
        if stage < len(CUTS):
            t, k = CUTS[stage]
            count = total(row[0] for d, row in s.table[t].items() if sum(d) == k)
            s.pos.append(count - s.one)

    def allowed(s, t, d):
        k = sum(d)
        return k + int(t in (H, B)) <= 7 and (t, k) not in CUTS[:s.stage]


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name('three_five.json.gz'), 'rt') as stream:
        certificates = json.load(stream)
    for i, cert in zip(range(len(CUTS) + 1), certificates, strict=True):
        s = ThreeFive(i)
        c, rem = residual(s, cert)
        err = sum(abs(rem.get(j, 0))*endpoint_bound(s, k) for k, j in s.ids.items() if j)
        if c + err >= 0:
            raise ValueError(f"stage {i} lacks strict separation")
        print(f"stage {i}   {len(s.ids)} variables   upper bound {c+err}")
