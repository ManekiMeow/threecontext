"""Local rank-two test on the varying triangle data in the two finite tables."""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
import lzma
from math import isqrt
from pathlib import Path


def check(p):
    k = (p-1)//6
    with lzma.open(Path(__file__).resolve().parents[1] / 'shared' /
                   f'ray_{p}.txt.xz', 'rt') as data:
        D = int(next(data))
        weights = {}
        for line in data:
            i, w = map(int, line.split())
            if i >= p:
                break
            weights[i] = w

    def key(y):
        return min((z-x)*pow(a-x, -1, p) % p for x, a, z in permutations((0, 1, y)))

    H = {pow(x, 6, p) for x in range(1, p)}
    counts = Counter(key(y) for y in H if (y-1) % p in H)
    assert sum(counts[i]*weights[i] for i in counts) == D
    h = sum(counts.values())
    assert h % 2 == 1
    lengths = [isqrt(D**2-k*weights[i]**2) for i in counts]
    if p == 1801:
        choices = product(*(range(-n, n+1, 2) for n in counts.values()))
        gap = min(abs(sum(u*v for u, v in zip(row, lengths))) for row in choices) - h
        assert gap == 6099872
    else:
        gap = ((h+1)//2)*min(lengths) - ((h-1)//2)*(1+max(lengths))
    assert gap > 0
    print(p, h, 'minimum absolute signed sum at least', Fraction(gap, D))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    for prime in (1801, 3457):
        check(prime)
