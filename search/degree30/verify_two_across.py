"""One neighbour feeding a column with two opposite neighbours.

The number of neighbours back is three in every maximal extension.
"""
import gzip
import json
from pathlib import Path

from model import total
from verify import residual
from verify_four_balanced import Balanced, bound
from verify_reverse_limit import ReverseFive, J


def cases():
    # (n,) tests a column of J with at least seven contacts in C.
    yield (1,)
    yield (2,)
    for p in (2, 3, 4):
        for q in range(p, 9-p):
            yield 1, p, q


def unsplit(p, q):
    return p == 2 and q in (2, 3, 6)


def opposite(p, q):
    return p + q == 8 and p >= 3


class TwoAcross(Balanced):
    def __init__(s, n, p=None, q=None):
        s.stage = 0
        pq = None if p is None or unsplit(p, q) else (p, q)
        ReverseFive.__init__(s, pq, n=n, h=8)
        if p is None:
            s.pos.append(total(row[0] for d, row in s.table[J].items()
                               if sum(d) >= 7) - s.one)
        elif unsplit(p, q):
            for d, row in s.table[J].items():
                num = int(sum(d) == 8-p) + int(sum(d) == 8-q)
                s.eq.append(row[0] - num*s.one)
            missed = total(v['r'] for v in s.rows[1, 1] if not v['flags'][J])
            s.eq.append(missed - 2*p*q*s.one)
        elif opposite(p, q):
            s.opposite()


def check(case, cert):
    s = TwoAcross(*case)
    c, rem = residual(s, cert)
    error = sum(abs(rem.get(i, 0))*bound(s, k) for k, i in s.ids.items() if i)
    if c + error >= 0:
        raise ValueError(f'No strict separation for {case}')
    print(case, len(s.ids), len(s.blocks), c + error)


if __name__ == '__main__':
    with gzip.open(Path(__file__).with_name('two_across.json.gz'), 'rt') as stream:
        certificates = json.load(stream)
    for case, cert in zip(cases(), certificates, strict=True):
        check(case, cert)
