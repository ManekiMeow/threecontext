"""Check the high-degree population constraints on marked and mixed samples."""

from fractions import Fraction as Q
from types import SimpleNamespace
from unittest.mock import patch

import joint_high
from joint_excess import PAIRS
from unequal import Form


def sample(e, f, swap):
    # Synthetic class populations only. No adjacency or feasibility is assumed.
    a = [(3, 7)] * f + [(6, 3)] * (e - f)
    b = [(3, 4), (5, 5)] + [(3, 5)] * 8
    c = [(5, 3), (3, 4)] + [(3, 3)] * 9
    if e > f and f % 2:
        a.pop()
        c[0] = (6, 3)
    a += [(4, 4)] * (10 - len(a))
    if swap:
        a, b, c = b, a, [d[::-1] for d in c]
    data = {None: 1}
    for side, events in enumerate((a, b, c)):
        for j, d in enumerate(events):
            t = Q(10, len(events)) + Q(2 * j - len(events) + 1, 200)
            for k, u in enumerate((1, t)):
                key = (side, d), k
                data[key] = data.get(key, 0) + u
    return data


def check(cases):
    samples = [(e, f, sample(e, f, swap)) for e, f in cases for swap in (False, True)]
    labels = sorted({key[0] for _, _, data in samples for key in data if key is not None})
    marks = [None] + [(i, k) for i in labels for k in (0, 1)]
    gram = {
        (i, j): Form({0: sum(data.get(i, 0) * data.get(j, 0) for _, _, data in samples)})
        for i in marks for j in marks
    }
    centre = {(i, j): None for i in labels for j in labels}
    system = SimpleNamespace(pos=[], one=Form({0: len(samples)}))
    with patch.object(joint_high.joint_population, "rows", return_value=(gram, centre)):
        joint_high.moments(system)

    def direct(e, f, data):
        for slack in (e - 1, 4 - e - f):
            yield slack
            for i in labels:
                n, t = data.get((i, 0), 0), data.get((i, 1), 0)
                for u in (n, t, 10 * n - 9 * t):
                    yield slack * u
        for num in (e, f, e + f):
            for k in (1, 2, 3):
                yield (num - k) * (num - k - 1)
        yield (e + f - 1) * (4 - e - f)

    got = [row.get(0, 0) for row in system.pos]
    expected = [sum(v) for v in zip(*(direct(*s) for s in samples), strict=True)]
    assert got == expected
    return min(got)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = PAIRS[1:]
    assert len(cases) == 8 and all(check([case]) >= 0 for case in cases)
    assert check(cases) >= 0
    assert check([(0, 0)]) < 0 and check([(3, 2)]) < 0
    print("Both orders, eight populations, their mixture and two negative controls passed.")
