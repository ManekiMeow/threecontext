"""Measure new constraints on a saved numerical proposal. No proof checks."""

import argparse
import gzip
import json
from math import fsum, isfinite
from pathlib import Path

import joint_five
import joint_list_variance as variance
from joint_spectral import degrees, root


def load(case, path=None):
    path = path or Path(__file__).with_name(f"proposal_{case}.json.gz")
    with gzip.open(path, "rt", encoding="utf-8") as file:
        data = json.load(file)
    if data["case"] != case or data["kind"] != "shifted numerical proposal":
        raise ValueError("unexpected data")
    s = joint_five.model(case, unit=False)
    coords = data["coordinates"]
    keys = {repr(k): j for k, j in s.ids.items()}
    if len(keys) != len(s.ids) or coords.keys() != keys.keys():
        raise ValueError("proposal and model coordinate keys differ")
    x = [0.0] * len(s.ids)
    for k, j in keys.items():
        x[j] = coords[k]
    if x[0] != 1 or not all(isfinite(f) for f in x):
        raise ValueError("nonfinite or unnormalized point")
    return s, x


def report(case, path=None):
    s, x = load(case, path)

    def evaluate(row):
        return fsum(x[j] * v for j, v in row.items())

    def count(n, mark):
        o = (10, 10, 11) if n == 10 else (11, 10, 10)
        return n * fsum(
            mark(h, k) * evaluate(root(s, o, (h, k), "r")) for h, k in degrees(s.views[o])
        )

    print(case, "shifted numerical proposal only", len(x), "coordinates")
    print(
        "Edges between tens and per mixed pair",
        count(10, lambda h, k: h),
        count(10, lambda h, k: k),
    )
    print(
        "X Y Z",
        count(11, lambda h, k: 5 in (h, k)),
        2 * count(10, lambda h, k: k == 5),
        2 * count(10, lambda h, k: h == 5),
    )
    print("Double fives per ten", count(10, lambda h, k: h == k == 5))
    start = len(s.pos)
    lists = variance.apply(s)
    split = variance.split(s)
    assert lists.keys() == split.keys()
    for i, o in enumerate(lists):
        rhs = 9 * fsum(evaluate(f) for line in variance.correction(s, o) for f in line)
        diff = evaluate(s.pos[start + i])
        print(
            o,
            "list LHS",
            rhs + diff,
            "RHS",
            rhs,
            "difference",
            diff,
            "stratified difference",
            evaluate(s.pos[start + len(lists) + i]),
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", choices=("YZ", "XYZ"))
    p.add_argument("--file", type=Path)
    args = p.parse_args()
    report(args.case, args.file)
