"""Check the retained-degree rectangle counts against direct complex averaging."""

from audit_minimum import audit
from marginals import rectangles
from verify_minimum import DEGREES, Minimum


class Rectangles(Minimum):
    def __init__(self):
        super().__init__()
        self.split_rows = {}

    def split(self, vals, keys, label):
        parts = list(super().split(vals, keys, label))
        self.split_rows[label] = dict(parts)
        yield from parts


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    s = Rectangles()
    s.build(DEGREES)
    n = len(s.eq)
    rectangles(s)
    audit(s)
    print("Verified", len(s.eq) - n, "additional rectangle equations")
