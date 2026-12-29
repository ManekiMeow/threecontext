"""Standard-library integer replay with profile-dependent error bounds."""
from collections import Counter
import gzip
import json
from pathlib import Path

from projections import Projected
from verify import residual


DEGREES = [(3, 3), (3, 4), (3, 5), (4, 4), (4, 5), (5, 5)]
FILE = Path(__file__).with_name('wide.json.gz')


def problem(degrees=DEGREES):
    d = sorted({pair for a, b in degrees for pair in [(a, b), (b, a)]})
    s = Projected()
    s.build(d)
    return s


def verify(s, certificate):
    """Bound each coefficient error proportionally to its profile probability."""
    constant, errors = residual(s, certificate)
    # Work in ninths. Moments have absolute value <= 10/9.
    total = 0
    bounds = Counter()
    for key, i in s.ids.items():
        w = abs(errors.get(i, 0))
        if not w:
            continue
        name = key[0]
        if name == 'moment':
            total += 10*w
            continue
        if name == 'energy':
            pair = s.pairs[(0, 1), ((0, 1),), key[1]]
            weight = 10
        elif name == 'through':
            dest, n = key[1]
            pair = s.pairs[(0, dest), (), n]
            weight = 10*n[1+dest][2]
        else:
            pair = s.pairs[name]
            weight = 90
        index, = pair.r
        bounds[index] += w*weight
    for dest in (0, 1):
        # The same R may represent several equiprobable profiles.
        multiplicities = Counter(next(iter(p.r)) for p in s.rows(dest))
        total += max((bounds[i]+m-1)//m for i, m in multiplicities.items())
    print(f'{len(s.ids)} variables, {len(s.blocks)} PSD blocks')
    if 9*constant + total >= 0:
        raise ValueError('no strict separation')
    print(f'0 <= nine times weighted sum <= {9*constant} + {total} = {9*constant+total} < 0')


if __name__ == '__main__':
    verify(problem(), json.loads(gzip.decompress(FILE.read_bytes())))
