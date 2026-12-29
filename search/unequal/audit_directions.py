"""Check the cost arithmetic, contact patterns and integer expansions for low directions."""

import gzip
import json
from fractions import Fraction as Q
from itertools import product

import eleven_directions
import five_directions
from audit_five import expand, unique


def constants():
    # A ten. Validate the deficit and averaging steps.
    assert 3 * Q(9, 25) > 1 and 2 * Q(9, 25) + Q(16, 53) > 1
    assert Q(9, 25) + Q(16, 53) > Q(3, 5)
    assert Q(8, 5) + Q(90, 53) < Q(84, 25)
    assert Q(84, 25) + Q(16, 25) == 4
    # In the eleven each of the two costs exceeds 2.4.
    low = Q(8, 53)
    double = Q(".352")
    cap = Q(9 * 2209, 23425)
    assert Q(".64") + 5 * Q(3, 8) > Q("2.4")
    assert 2 * Q(".822") + 2 * Q(".378") == Q("2.4")
    assert 0 < 2 * (cap - Q(".84")) < Q(".018")
    for m, cost in enumerate(map(Q, ["1.323", "1.830", "2.25", "2.623"]), 3):
        assert cost + (6 - m) * Q(".378") > Q("2.4")
        assert cost > m * Q(".4225") + min(m - 1, 3) * Q(".018")
    assert [d for d in range(1, 7) if max(double * d, Q(".8")) + low * (12 - 2 * d) < 2] == [3]
    assert 7 - 2 * (1 - double) - 6 * cap > Q(".61")
    assert 7 - 3 * (1 - double) - 5 * cap > Q(".812")
    assert 9 * Q(".1793") < 2 * Q(".812")
    assert Q("5.095") > 6 - 6 * low
    assert 12 * Q(".4225") + 2 * (7 - 3 * (1 - double) - 6 * Q(".84")) == Q("5.102")


def patterns():
    def orbit(m):
        return min(sum(((m >> j) & 1) << (j ^ k) for j in range(4)) for k in range(4))

    # XOR with 1 interchanges columns, XOR with 2 interchanges rows.
    assert {orbit(m) for m in range(1, 16)} == {orbit(m) for m in (1, 3, 5, 7, 9, 15)}
    for size in (10, 11):
        reps = set()
        for x, y in product(range(4), repeat=2):
            h, k = sorted([x.bit_count(), y.bit_count()], reverse=True)
            if h < 2 or (size == 11 and k == 1):
                reps.add(((1 << h) - 1, (1 << k) - 1))
        assert reps == {key[0] for key in five_directions.averaged(size).ids if len(key) == 2}


def replay(module, radius):
    certs = json.loads(gzip.decompress(module.FILE.read_bytes()), object_pairs_hook=unique)
    values = []
    for name, s in module.tests():
        v = expand(s, certs.pop(name))
        values.append(v[0] + radius * sum(map(abs, v[1:])))
    assert not certs and max(values) < 0
    print(len(values), "tests, largest upper bound", max(values))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    constants()
    patterns()
    replay(five_directions, 10)
    replay(eleven_directions, 1)
