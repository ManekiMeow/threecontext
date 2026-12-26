"""When a singleton feeds a (4,2) column, its two opposite neighbours
partition the six remaining rows into two triples.
"""
from pathlib import Path
import gzip
import json

from model import total
from verify import residual
from verify_reverse_limit import ReverseFive, J, D, endpoint_bound


def unsplit(p, q):
    return (p, q) in ((0, 1), (0, 2), (0, 4), (0, 5), (1, 1), (1, 5))


def cases():
    """Unordered exclusive counts, with the balanced partition omitted."""
    for p in range(3):
        for q in range(max(p, 1), min(6, 7-p)):
            yield p, q


def violation(stage, t, d):
    """The counts tested one at a time in the (2,3) case."""
    return (
        t == D and sum(d) <= 2,
        t == D and not any(d[1:]),
        t == D and sum(d) >= 5,
    )[stage]


class FourTwo(ReverseFive):
    def __init__(s, p, q, stage=0):
        s.stage = stage
        simple = unsplit(p, q)
        super().__init__(None if simple else (p, q), n=3, h=8)
        if simple:
            for d, (n, *other) in s.table[J].items():
                s.eq.append(n - (int(sum(d) == 6-p) + int(sum(d) == 6-q))*s.one)
            missed = total(a['r'] for a in s.rows[1, 1] if not a['flags'][J])
            s.eq.append(missed - 2*p*q*s.one)
        if (p, q) != (2, 3):
            return

        if stage < 3:
            count = total(z[0] for t, tab in enumerate(s.table)
                          for d, z in tab.items() if violation(stage, t, d))
            s.pos.append(count - s.one)

    def allowed(s, t, d):
        return not any(violation(k, t, d) for k in range(s.stage))


def check(p, q, stage, cert):
    s = FourTwo(p, q, stage)
    c, rem = residual(s, cert)
    error = sum(abs(rem.get(i, 0))*endpoint_bound(s, k) for k, i in s.ids.items() if i)
    if c + error >= 0:
        raise ValueError(f'{p} {q} stage {stage} lacks strict separation')
    print(f'{p} {q} {stage}   {len(s.ids)} variables, {len(s.blocks)} blocks, upper bound {c+error}')


if __name__ == '__main__':
    with gzip.open(Path(__file__).with_name('four_two.json.gz'), 'rt') as stream:
        certificates = json.load(stream)
    for p, q in cases():
        for stage in range(4 if (p, q) == (2, 3) else 1):
            check(p, q, stage, certificates[f'{p}{q}{stage}'])
