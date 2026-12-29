"""Large degrees when all six directions in a maximal extension have minimum three."""

import gzip
import json

import joint
import joint_angles
import joint_corr_any
import joint_strength
from joint_cert import count, A, C, path, unit_rows
from verify import verify


def problem():
    s = joint.problem(A, 3, 11)
    joint_strength.floors(s)
    joint_angles.apply(s)
    joint_corr_any.apply(s)
    s.dedup()
    # With minimum three, four vertices are missed in every direction.
    a = 2 * count(s, A, lambda d: max(d) >= 6)
    b = 2 * count(s, A, lambda d: max(d) >= 7)
    c = count(s, C, lambda d: max(d) >= 6)
    unit_rows(s, cross=True)
    s.pos.append(a + b + c - 5 * s.one)
    return s


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    with gzip.open(path("min_three"), "rt") as f:
        verify(problem(), json.load(f))
