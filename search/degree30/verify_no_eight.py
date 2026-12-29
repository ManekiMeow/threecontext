"""No singleton with eight opposite contacts in a (10,10,10) support."""
from pathlib import Path
import gzip
import json

from model import total
from verify import residual
from verify_four_balanced import Balanced, bound
from verify_reverse_limit import ReverseFive, B, D, H, J


# Degrees in C, including x. The stages in one round share the same model.
ROUNDS = (
    ((D, 1), (H, 2)),
    ((H, 8), (D, 7)),
    ((D, 2), (H, 7), (D, 6), (H, 6)),
    (None,),
)


def cases():
    for k, tests in enumerate(ROUNDS):
        for test in tests:
            yield k, test


def degree(t, d):
    return sum(d) + int(t == H)


class Eight(Balanced):
    def __init__(s, k, test):
        s.round = k
        ReverseFive.__init__(s, (3, 4), n=2, h=8)
        s.opposite()
        s.difference()
        s.strengthen()
        if test is not None:
            t, u = test
            count = total(row[0] for d, row in s.table[t].items() if degree(t, d) == u)
            s.pos.append(count - s.one)

    def allowed(s, t, d):
        if t in (B, J):
            return True
        if s.round and t == D and degree(t, d) == 8:
            # A D-column seeing eight could meet no A-column after round 0.
            return False
        return all((t, degree(t, d)) not in tests for tests in ROUNDS[:s.round])


def check(case, cert):
    s = Eight(*case)
    c, rem = residual(s, cert)
    error = sum(abs(rem.get(i, 0))*bound(s, k) for k, i in s.ids.items() if i)
    if c + error >= 0:
        raise ValueError(f'No strict separation for {case}')
    print(case, len(s.ids), len(s.blocks), c + error)


if __name__ == '__main__':
    with gzip.open(Path(__file__).with_name('no_eight.json.gz'), 'rt') as stream:
        certificates = json.load(stream)
    for case, cert in zip(cases(), certificates, strict=True):
        check(case, cert)
