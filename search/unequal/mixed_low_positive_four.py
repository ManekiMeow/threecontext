"""Audit signed and thresholded degrees with the original subcubic duals."""

import gzip
import json
import sys
from pathlib import Path

DEGREE = Path(__file__).resolve().parents[1] / "degree30"
sys.path.insert(0, str(DEGREE))
from verify_subcubic import CASES, build, verify

D = 6_000_000


def audit(case, dual):
    s = build(*case)
    upper = verify(s, dual)
    keys = list(s.ids)
    roots = {i for i, key in enumerate(keys) if key[0] == "root"}
    charges = []
    caps = []
    # In build(), a contact sum has one root and +1 times all
    # incident flow variables with the same profile key.
    for f, y in zip(s.eq, dual[0], strict=True):
        if not (roots.intersection(f) and all(v >= 0 for v in f.values())):
            continue
        if not any(keys[i][0] == "flow" for i in f):
            continue
        (root,) = roots.intersection(f)
        key = keys[root][1]
        assert f == {root: 1} | {
            i: 1
            for i, tag in enumerate(keys)
            if tag[0] == "flow" and tag[1] == key and tag[2][0]
        } | {
            i: 0
            for i, tag in enumerate(keys)
            if tag[0] == "flow" and tag[1] == key and not tag[2][0]
        }
        assert y <= 0
        charges.append((root, -y))
    assert sorted(i for i, _ in charges) == sorted(roots)
    # The leaf cap is 27 per leaf less 75 times its weight w=9p.
    for f, z in zip(s.pos, dual[1], strict=True):
        if any(f.get(i) == -75 and len(keys[i][1][1]) == 1 for i in roots):
            caps.append(z)
    leaves = case[0]
    sides = 1 if leaves[0] == leaves[1] else 2
    assert len(caps) == sum(leaves[:sides])
    # At zero threshold all nine noncubic cases pass as-is.
    # For threshold 1/D and <=27 retained edges only D_defect >=3 occurs.
    if case[2] >= 3:
        charge = sides * 10 * 9 * 9 * max(c for _, c in charges)
        charge += 75 * 9 * 3 * 9 * sum(caps)
        assert D * upper + charge < 0
    return len(charges)


def main():
    with gzip.open(DEGREE / "subcubic.json.gz", "rt") as fp:
        duals = json.load(fp)
    print([audit(case, dual) for case, dual in zip(CASES, duals, strict=True)])


if __name__ == "__main__":
    main()
