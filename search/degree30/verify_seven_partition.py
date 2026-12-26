"""Only the partition into three and four survives the two-column tests."""
from pathlib import Path
import gzip
import json

from model import total
from verify import residual
from verify_four_balanced import Balanced, bound
from verify_reverse_limit import ReverseFive, B, D, H, J


def cases():
    for p in (1, 2, 3):
        for q in range(p, 8-p):
            if (p, q) != (3, 4):
                yield p, q, 0
    yield 3, 3, 1


def unsplit(p, q):
    return p == 1 and q in (1, 2, 5, 6)


def hits(t, d):
    return sum(d) + int(t == H)


class SevenPartition(Balanced):
    def __init__(s, p, q, stage):
        s.stage = stage
        pq = None if unsplit(p, q) else (p, q)
        ReverseFive.__init__(s, pq, n=2, h=8)
        if pq is None:
            for d, row in s.table[J].items():
                num = int(sum(d) == 7-p) + int(sum(d) == 7-q)
                s.eq.append(row[0] - num*s.one)
            missed = total(v['r'] for v in s.rows[1, 1] if not v['flags'][J])
            s.eq.append(missed - 2*p*q*s.one)
        if pq in ((2, 4), (3, 3)):
            s.opposite()
            s.difference()
            s.strengthen()
        if pq == (3, 3) and not stage:
            count = total(row[0] for t, tab in enumerate(s.table)
                          for d, row in tab.items() if t in (D, H) and hits(t, d) <= 2)
            s.pos.append(count - s.one)

    def allowed(s, t, d):
        return not s.stage or t in (B, J) or 3 <= hits(t, d) <= 7


def check(case, cert):
    s = SevenPartition(*case)
    c, rem = residual(s, cert)
    error = sum(abs(rem.get(i, 0))*bound(s, k) for k, i in s.ids.items() if i)
    if c + error >= 0:
        raise ValueError(f'No strict separation for {case}')
    print(case, len(s.ids), len(s.blocks), c + error)


if __name__ == '__main__':
    with gzip.open(Path(__file__).with_name('seven_partition.json.gz'), 'rt') as stream:
        certificates = json.load(stream)
    for case, cert in zip(cases(), certificates, strict=True):
        check(case, cert)
