"""Audit which mixed class products are visible to the small list tests.

Only the incidence/quotient part of the directional model is needed.
All coefficient ranks are exact. Point evaluations are descriptive.
"""

import argparse
import gzip
import json
from math import fsum
from pathlib import Path

from audit_list_coupling import rank
import joint_five
import joint_incidence
import joint_list_balance
import joint_list_frames
import joint_list_means
import joint_list_variance
import joint_quotient
import unequal


def check(case, path):
    with gzip.open(path, "rt") as f:
        data = json.load(f)
    if data["kind"] != "shifted numerical proposal" or data["case"] != case:
        raise ValueError("unexpected proposal")
    s = unequal.build((10, 10, 11), joint_five.records(case), twice=True)
    joint_incidence.apply(s)
    joint_quotient.apply(s)
    old = len(s.ids)
    V = joint_list_variance.split(s)
    means = joint_list_means.apply(s)
    groups = {
        "V": list(V.values()),
        "L": [means[o] for o in V],
        "Q": [means["all"]],
        "F": [means["frame"]],
        "K": list(joint_list_frames.apply(s).values()),
        "B": list(joint_list_balance.apply(s).values()),
    }
    assert len(s.ids) == old
    free = {j for key, j in s.ids.items() if key[0] == "quotient"}
    x = {j: data["coordinates"][repr(key)] for key, j in s.ids.items()}

    def part(row):
        return {k: v for k, v in row.items() if k in free and v}

    rows = {
        key: [part(row) for M in blocks for line in M for row in line]
        for key, blocks in groups.items()
    }

    def size(name):
        return rank(r for key in name for r in rows[key] if r)

    r = 37 if case == "YZ" else 45
    expected = {"B": 0, "V": r, "VL": r, "Q": 19, "QFK": 19, "K": 5,
                "VK": r + 5, "VQ": r + 8, "VLQFK": r + 8}
    for name, value in expected.items():
        actual = size(name)
        print(case, name, actual, "expected", value)
        assert actual == value

    for o, K, B in zip(V, groups["K"], groups["B"], strict=True):
        # Drop the two list transfers and cancel both exterior list terms.
        keep = (0, 1, 2, 3, 6, 7)
        transform = [[(i, 1), (8 + i, -4)] if i < 2 else [(i, 1)] for i in keep]
        M = [
            [unequal.total((a * b) * K[i][j] for i, a in left for j, b in right)
             for right in transform] for left in transform
        ]
        assert all(not part(f) for line in M for f in line)
        w = (-2, 1, 2, -1, 4, -8)
        f = unequal.total((w[i] * w[j]) * row for i, line in enumerate(M)
                          for j, row in enumerate(line))
        def evaluate(form):
            return fsum(x[k] * v for k, v in form.items())
        print(case, o, "frame/400", evaluate(f) / 400,
              "balance/3", evaluate(joint_list_balance.direction(B)) / 3)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", choices=("YZ", "XYZ"))
    p.add_argument("--file", type=Path)
    args = p.parse_args()
    check(args.case, args.file or Path(__file__).with_name(f"proposal_{args.case}.json.gz"))
