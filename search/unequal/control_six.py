"""Controls for the new six-degree domain, root weights and compressed amplitudes."""

from collections import Counter
from math import lcm
from unittest.mock import patch

import joint_five_marks
import joint_high
import joint_six
from check_high_profiles import profiles
from control import h33, psd_rank
from control_edge_totals import physical
from control_full import instance


def domain():
    allowed = profiles(6)
    # A prohibited pair has two marks in the eleven. Neither degree list
    # includes the other mark, so sum the private and common cells directly.
    banned = set()
    for r in allowed:
        o, dest, edge, cells = r
        if o[0] == 11 and not dest and all(
            any(row[k] + row[2] == 6 for row in cells[1:]) for k in (0, 1)
        ):
            banned.add(r)
    assert allowed - banned == joint_six.profiles()
    print("ordered profiles", len(allowed), "minus", len(banned), "=", len(allowed - banned))


def split(extra):
    """Split one H33 line into three unequal events, and optionally split two more."""
    _, gram = h33()
    parts = {9: (1, 2, 5)}
    if extra:
        parts.update({21: (3, 5), 22: (2, 6)})
    labels = [(i, u) for i in range(33) for u in parts.get(i, (8,))]
    matrix = [
        [gram[i][j] * u * v if i != j else 8 * gram[i][i] * u * int(k == l)
         for l, (j, v) in enumerate(labels)]
        for k, (i, u) in enumerate(labels)
    ]
    return (9, 14, 14 if extra else 12), matrix


def check(sizes, gram):
    psd_rank(gram)
    data, s, values = instance(sizes, gram)
    den = data.G[-1][-1] * lcm(data.L, data.G[-1][-1]) * len(s.aut)
    degrees = [max(len(data.E[i].intersection(c)) for c in data.C)
               for a in data.C for i in a]
    e = degrees.count(6)
    assert max(degrees) == 6 and 1 <= e <= 4

    def ev(form):
        return sum(values[j] * c for j, c in form.items())

    reference = {}
    for o in s.views:
        ref = reference[o] = Counter()
        for d, _, vals in physical(data, o):
            for j, t in enumerate(vals):
                ref[d, j] += t

    seen = Counter()
    original = joint_five_marks._positive

    def positive(system, o, d, marks):
        k = seen[o, d]
        seen[o, d] += 1
        factor = (e - 1, 4 - e)[k]
        for j, row in enumerate(marks):
            if row is None:
                assert j in (5, 6)
                continue
            assert den * o[0] * ev(row) == values[0] * factor * reference[o][d, j]
        original(system, o, d, marks)

    s.eq, s.pos, s.blocks = [], [], []
    with patch.object(joint_five_marks, "_positive", positive):
        joint_six.root_weights(s)
    assert seen and set(seen.values()) == {2}
    joint_six.amplitude(s)
    joint_high.moments(s)
    assert len(s.ids) == len(values)
    assert all(ev(row) >= 0 for row in s.pos)
    for b in s.blocks:
        psd_rank([[ev(row) for row in line] for line in b])
    print(sizes, "sixes", e, "weighted roots", sum(seen.values()),
          "inequalities", len(s.pos), "Gram blocks", len(s.blocks))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    domain()
    check(*split(False))
    check(*split(True))
