"""Evaluate the two ordinary variance multipliers on other saved points.

Only the two six-column blocks and their scalar rows are transferred.
No full certificate for another case is implied.
"""

from fractions import Fraction
import gzip
import json
from pathlib import Path

import joint_five
import joint_incidence
import joint_list_variance
import unequal

HERE = Path(__file__).parent


def read(name):
    with gzip.open(HERE / name, "rt") as f:
        return json.load(f, parse_float=Fraction)


def score(case, points, proof):
    s = unequal.build((10, 10, 11), joint_five.records(case), twice=True)
    joint_incidence.apply(s)
    groups = joint_list_variance.apply(s)
    if list(groups) != [(10, 10, 11), (11, 10, 10)]:
        raise ValueError("unexpected context orders")
    tests = []
    for o, L, weight, scalar in zip(
        groups, proof["factors"][-2:], proof["nonnegative"][-2:], s.pos[-2:], strict=True
    ):
        G = groups[o]
        if len(G) != 6 or [len(line) for line in L] != list(range(1, 7)) or weight < 0:
            raise ValueError("unexpected variance data")
        f = weight * scalar
        norm = weight * 34
        for i in range(6):
            for j in range(6):
                a = sum(L[i][k] * L[j][k] for k in range(min(i, j) + 1))
                f.add(G[i][j], a)
                if i == j:
                    norm += a
        tests.append((f, norm))

    for point in points:
        data = read(f"proposal_{point}.json.gz")
        if data["case"] != case or data["kind"] != "shifted numerical proposal":
            raise ValueError("unexpected point")
        x = {j: Fraction(data["coordinates"][repr(k)]) for k, j in s.ids.items()}
        for o, (f, norm) in zip(groups, tests, strict=True):
            value = sum(v * x[j] for j, v in f.items())
            print(point, o[0], "normalized variance score", float(value / norm))
            if point in ("YZ", "XYZ") and value >= 0:
                raise ValueError("expected the archived point to fail")


if __name__ == "__main__":
    proof = read("joint_five_YZ_variance.json.gz")
    score("YZ", ["YZ", "YZv"], proof)
    score("XYZ", ["XYZ"], proof)
