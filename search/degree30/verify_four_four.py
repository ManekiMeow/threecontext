"""Exclude a degree-(4,4) column whose neighbour on one side is a leaf."""

import gzip
import json
from pathlib import Path

from model import total
from verify import residual
from verify_reverse_limit import ReverseFive, H, endpoint_bound


class FourFour(ReverseFive):
    """Use a three-row group S and six-row group R, as well as x."""

    def __init__(self, stage):
        self.stage = stage
        super().__init__(n=3, h=6)
        if stage < 2:
            # At least one H-column violates the current bound.
            def bad(d):
                return sum(d) < 3 if stage == 0 else sum(d) > 3

            count = total(row[0] for d, row in self.table[H].items() if bad(d))
            self.pos.append(count - self.one)

    def allowed(self, t, d):
        """Impose only bounds proved in earlier stages."""
        if t != H or self.stage == 0:
            return True
        return sum(d) >= 3 if self.stage == 1 else sum(d) == 3


def check(stage, cert):
    s = FourFour(stage)
    c, rem = residual(s, cert)
    error = sum(abs(rem.get(i, 0))*endpoint_bound(s, k) for k, i in s.ids.items() if i)
    if c + error >= 0:
        raise ValueError(f'Stage {stage} lacks strict separation')
    print(f'{stage}  {len(s.ids)} variables, {len(s.blocks)} blocks, upper bound {c+error}')


if __name__ == '__main__':
    with gzip.open(Path(__file__).with_name('four_four.json.gz'), 'rt') as stream:
        certs = json.load(stream)
    for stage, cert in zip(range(3), certs, strict=True):
        check(stage, cert)
