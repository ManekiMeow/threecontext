"""Cross-check on equal sizes, and closure and counts for the three new shapes."""

from pathlib import Path
import sys
from profiles import CASES, catalog, counts

sys.path.append(str(Path(__file__).resolve().parent.parent / "audit30"))
from pair_types import admitted

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    assert {((0, d), ((0, 1),) if e else (), n) for _, d, e, n in catalog(CASES[0])} == admitted()
    for shape in CASES:
        for lo, hi in [(1, 12), (3, 12), (3, 4)]:
            print(shape, (lo, hi), counts(shape, lo, hi))
        print(shape, "uniform", counts(shape, 1, 12, True, True))
    print(CASES[3], "actual support, degrees at most three", counts(CASES[3], 1, 3, False))
