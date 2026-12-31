"""Finite checks for the uniform triangle obstruction. Run with Python 3."""
from math import gcd, isqrt
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'shared'))
from route_b_lift import DECOMPOSITIONS


def check_sectors():
    blocks = [tuple(enumerate(map(int, word)))
              for line in DECOMPOSITIONS for word in line.split()]
    def neighbours(v):
        return {u for block in blocks if v in block for u in block if u != v}
    assert blocks[0] == ((0, 0), (1, 0), (2, 1), (3, 3))
    assert neighbours((1, 0)) & neighbours((2, 1)) == {(0, 0), (3, 3)}


def obstruction(k, h, m):
    if h*h < m*k:
        return 'Cauchy'
    if h*h == m*k:
        return 'aligned'
    divisor = 4*(h*h-m*k)//gcd(h*h, 4*m*k)
    assert k % divisor != 0
    return divisor


def check_blowups(k, h, m):
    # For any possible clone count t, t*h^2 - m*k must divide m^2*k^3.
    n = m*m*k**3
    candidates = []
    for i in range(1, isqrt(n)+1):
        if n % i:
            continue
        for divisor in {i, n//i}:
            t, rem = divmod(divisor+m*k, h*h)
            if rem == 0:
                candidates.append(t)
                obstruction(t*k, t*h, m)
    assert sorted(candidates) == ([380*m] if k == 380 else [])


def check_prime(p):
    assert all(p % i for i in range(2, int(p**0.5)+1))
    H = {pow(x, 6, p) for x in range(1, p)}
    assert p-1 in H
    S = {x for x in H if (x-1) % p in H}
    # Vertices of N(0) reachable from 1 by walks of length exactly j.
    # An entire layer implies both sides of the double cover are reached.
    reached = {1}
    for _ in range(12):
        reached = {x*y % p for x, y in product(reached, S)}
        if reached == H:
            break
    assert reached == H
    k, h = len(H), len(S)
    for m in (1, 3):
        check_blowups(k, h, m)
    print(p, k, h, obstruction(k, h, 1), obstruction(k, h, 3))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    check_sectors()
    print('p k h base lift')
    for prime in (1801, 1933, 2089, 2281, 2341, 3457):
        check_prime(prime)
