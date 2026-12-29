"""Exact replay of two degree-dependent variants of Proposition 3.93b."""
from fractions import Fraction as Q

from ten_row_bound import ROOT, coefficients, supports, upper

GROUPS = [set(range(i, i + 10)) for i in (0, 10, 20)]


def opus_inputs():
    # Keep the original zero-based labels from commit 1182482, including gaps.
    data = ROOT / 'ten_row_opus.txt'
    lines = data.read_text().splitlines()
    assert len(lines) == 28
    for i, line in enumerate(lines):
        if i not in (3, 22):
            nums = list(map(int, line.split()))
            edges = tuple(sorted(zip(nums[::2], nums[1::2], strict=True)))
            assert upper(coefficients(edges)) >= 0
            yield 'Opus', str(i), edges


def correction(edges, check_singleton=False):
    adj = [set() for _ in range(30)]
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    degrees = [min(len(X & adj[i]) for X in GROUPS if i not in X)
               for i in range(30)]
    if check_singleton:
        # Independent combinatorial observation, not used to evaluate a bound.
        x, = [i for i, k in enumerate(degrees) if k == 1]
        A, = [X for X in GROUPS if x not in X and len(adj[x] & X) > 1]
        assert any(len(adj[i] & A) == 2 for i in GROUPS[x//10] - {x})
    return [{1: Q(16, 25), 2: Q(1, 15)}.get(k, Q(0)) for k in degrees]


def charge(z, delta):
    # Bound sum p_i z_i, allocating the residual deficit to a minimizer.
    return sum(sum((1-delta[i])*z[i] for i in X)
               - (1-sum(delta[i] for i in X))*min(z[i] for i in X)
               for X in GROUPS)/9


def check():
    if not __debug__:
        raise RuntimeError("Run without -O")
    groups, seen = {}, set()
    for source, label, edges in [*opus_inputs(), *supports()]:
        key = tuple(sorted(edges))
        assert key not in seen and len(set(key)) == len(key)
        seen.add(key)
        delta = correction(edges, source == 'Opus')
        test1 = upper(coefficients(edges, divisor=4, correction=delta))
        test2 = charge(coefficients(edges, correction=delta), delta)
        assert test1 < -Q(3, 100000) and test2 < -Q(1, 10), (source, label)
        groups.setdefault(source, []).append((test1, test2))
    assert {k: len(v) for k, v in groups.items()} == {
        'Opus': 26, 'development': 118, 'leader': 1, 'additional': 357}
    for source, bounds in groups.items():
        a, b = map(max, zip(*bounds))
        print(f'{source}: {len(bounds)} inputs, maxima {float(a):.12g}, {float(b):.12g}')


if __name__ == '__main__':
    check()
