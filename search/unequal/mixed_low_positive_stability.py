"""Pay total positive leakage for all noncubic degree-at-most-three tests."""

import gzip
import json

from mixed_low_positive_four import CASES, DEGREE, audit, build, verify


def main():
    with gzip.open(DEGREE / "subcubic.json.gz", "rt") as fp:
        duals = json.load(fp)
    for case, dual in zip(CASES, duals, strict=True):
        audit(case, dual)
        upper = verify(build(*case), dual)
        y, z, _ = dual
        # Both orientations, including the averaged ones at a factor of two.
        charge = 18 * max(-v for v in y) + 75 * 9 * 3 * sum(case[0]) * max(z)
        assert 25_000_000 * upper + charge < 0
    print(len(duals), "total leakage bounds passed")


if __name__ == "__main__":
    main()
