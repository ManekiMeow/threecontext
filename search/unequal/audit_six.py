"""Audit the local six-from-eleven reductions. Run with assertions enabled."""

import gzip
import json
from itertools import combinations, permutations, product

import six_from_eleven as first
import six_common as second
from audit_five import expand, unique
from audit_seven import check_entries
from verify import residual


def covers(t):
    """Independently form and quotient all minimal covers by singletons and pairs."""
    choices = (1, 2, 4, 3, 5, 6)

    def equivalent(row):
        for perm in permutations(range(3)):
            if tuple(t[j] for j in perm) == t:
                yield tuple(sorted(sum(((h >> j) & 1) << perm[j] for j in range(3)) for h in row))

    # A minimal cover has a private element per member.
    def minimal(row):
        return all(any(h >> j & 1 for h in row) for j in range(3)) and all(
            any(sum((h >> j) & 1 for h in row) == 1 and (m >> j) & 1 for j in range(3))
            for m in row
        )

    all_rows = [r for size in (2, 3) for r in combinations(choices, size) if minimal(r)]
    found = [r for r in first.masks_for("1-" + "".join(map(str, t))) if len(r) > 1]
    assert all(minimal(r) for r in found)
    assert {min(equivalent(r)) for r in found} == {min(equivalent(r)) for r in all_rows}


def initial():
    expected = {(s, t) for s in range(1, 9) for t in product(range(1, 9), repeat=3)
                if t[0] <= t[1] <= t[2] and s + t[0] >= 3 and s + sum(t) <= 8}
    assert {(s, t) for _, s, t in first.profiles()} == expected
    assert first.OPEN == {"2-122", "2-123", "3-122", "2-222"}
    for name, s, t in first.profiles():
        if name in first.OPEN:
            continue
        masks = first.masks_for(name)
        if s == 1:
            covers(t)
            assert {m[0] for m in masks if len(m) == 1} == (
                {7, 9, 11} if t == (2, 2, 2) else {9, 11, 12}
            )
        else:
            assert masks == [()]
        for m in masks:
            yield f"{name} {m}", first.system(s, t, m)


def refined():
    expected = set()
    for s, m in ((2, 2), (2, 3), (3, 2)):
        n = 11 - s - 1 - 2 - m
        expected.add((s, m, n, None))
        for e in range(2, n):
            expected.update((s, m, e, k) for k in range(4))
    expected -= {(2, 2, 2, 1), (2, 2, 2, 2)}
    assert set(second.cases()) == expected
    for s, m, e, k in second.cases():
        yield f"{s}-12{m} {e} {k}", second.trial(s, m, e, k)


def check(file, cases):
    with gzip.open(file, "rt") as f:
        data = json.load(f, object_pairs_hook=unique)
    values = []
    count = 0
    for name, model in cases():
        cert = data.pop(name)
        assert max(model.n) <= 7
        r = expand(model, cert)
        c, v = residual(model, cert)
        assert r == [c] + [v.get(i, 0) for i in range(1, len(r))]
        values.append(c + 10 * sum(map(abs, r[1:])))
        matrix = [[model.adj(i, j) for j in model.V] for i in model.V]
        count += check_entries(model, matrix)
    assert not data and max(values) < 0
    print(len(values), "certificates,", count, "column pairs, largest upper bound", max(values))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(first.FILE, initial)
    check(second.FILE, refined)
