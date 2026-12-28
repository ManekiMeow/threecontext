"""Third-mark exclusions of the last three eight-six patterns."""

import gzip
import json
import sys
from itertools import product, permutations
from pathlib import Path
from two_sevens import build
from rowcaps import verify

FILE = Path(__file__).with_suffix(".json.gz")
PAIRS = [((3,), (3, 7, 12)), ((3,), (3, 13, 14)), ((1, 3), (3, 12))]


def masks(n, lists):
    def perm(m, p):
        return sum(((m >> i) & 1) << j for j, i in enumerate(p))

    group = [p for p in permutations(range(n)) if tuple(sorted(perm(m, p) for m in lists)) == lists]
    for m in range(1 << n):
        if all(perm(m, p) >= m for p in group):
            yield m


def case(X, Y, a, b, h):
    S = [(0, 1)] * 3 + [(0, 7)] + [(1, 1)] * 6
    if h:
        S.append((1, h))
    S.append((1, 4 - h))
    C = len(S)
    S += [(2, 1)] * 4 + [(2, 7)]
    L = [u << 4 for u in X] + list(Y)
    mask = a + 16 * b

    def edge(i, j):
        if i > j:
            return edge(j, i)
        if S[i][0] == S[j][0] or i == 3:
            return None
        if i < 3 and j < C:
            if i == 0:
                return j < 8 or j >= 10
            if i == 1:
                return j >= 8
            return bool(mask >> (j - 4) & 1) if j < 10 else bool(h and j == 10)
        if j == C + 4:
            return False if i < 2 else None
        u = L[j - C]
        if i < 2:
            return (i == 0) == (j - C < len(X))
        if i == 2:
            return not bool(mask & u)
        if i >= 10:
            return False
        return bool(u >> (i - 4) & 1)

    s = build(S, edge)
    def p(i):
        return s.var("p", i)

    s.pos[:2] = [7 * s.one - 135 * p(0), 5 * s.one - 54 * p(1)]
    s.pos.extend([8 * p(2) + p(0) + p(1) - s.one, 2 * s.one - 9 * p(0) - 18 * p(1)])
    if mask.bit_count() + h == 3:
        s.pos.append(71 * s.one - 640 * p(2))
    return s


def cases():
    for u, (X, Y) in enumerate(PAIRS):
        for a, b, h in product(masks(4, Y), masks(2, X), range(4)):
            if 3 <= a.bit_count() + b.bit_count() + h <= 4:
                yield (u, a, b, h), case(X, Y, a, b, h)


def run(create=False):
    if not __debug__:
        raise ValueError("use ordinary assertions")
    if create:
        from generate import solve, round_dual

        data = []
    else:
        data = json.loads(gzip.decompress(FILE.read_bytes()))
    for i, (tag, s) in enumerate(cases()):
        if create:
            z = solve(
                s, options={"static_regularization_constant": 1e-6, "direct_solve_method": "faer"}
            )
            data.append(round_dual(s, z) if z.z[0] < -1e-8 else None)
            if data[i] is None:
                raise ValueError(tag, z.status)
        verify(s, data[i])
    assert i + 1 == len(data) == 126
    print(len(data), sum(q is not None for q in data))
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    run("--generate" in sys.argv)
