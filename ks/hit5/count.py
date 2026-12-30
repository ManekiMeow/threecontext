"""Aggregate high memberships using the dimension-free moment model."""

from collections import Counter as C
from pathlib import Path
import json
import lzma
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "hit"))
from hidden import build, check


def inputs():
    B, L, H, n, w, N, g, cells = build(3, True, report_cells=True)
    total = sum((x for i, x in enumerate(cells) if (i % 8).bit_count() >= 2), C())
    row = C({i: 30 * v for i, v in w.items()})
    row.subtract({i: 2 * v for i, v in N.items()})
    row.subtract({i: 16 * v for i, v in g.items()})
    high = C({i: 3 * v for i, v in N.items()})
    high.subtract({i: 15 * v for i, v in total.items()})
    return B, L, H + [row, high], n, next(iter(w))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    with lzma.open(Path(__file__).with_name("high3.xz"), "rt") as f:
        certificate = json.load(f)
    base, err = check(inputs(), certificate)
    # Raise 30 to 1253/40 in the penultimate inequality.
    bound = 40 * (base + 16 * err) + 53 * certificate[1][-2]
    print("Three labels, at most one fifth high", bound)
    assert bound < 0
