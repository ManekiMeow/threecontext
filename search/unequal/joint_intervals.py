"""Exact outer intervals for joint linear forms and Gram entries. No SDP solver."""

from math import isqrt


class Bounds:
    """Store D times the endpoints as integers. None means unbounded."""

    D = 1 << 50

    def __init__(self, s):
        n = len(s.ids)
        self.lo = [None] * n
        self.hi = [None] * n
        if s.one != {0: 1}:
            raise ValueError("constant")
        self.lo[0] = self.hi[0] = self.D
        self.s = s
        for rows in [s.eq, s.pos, *(line for block in s.blocks for line in block)]:
            for row in rows:
                if any(
                    type(v) is not int or type(j) is not int or not 0 <= j < n
                    for j, v in row.items()
                ):
                    raise ValueError("invalid coefficient")

    def upper(self, row, sign=1):
        a = 0
        for j, v in row.items():
            if v:
                x = self.hi[j] if sign * v > 0 else self.lo[j]
                if x is None:
                    return None
                a += v * x
        return sign * a

    def tighten(self, row, sign=1, slack=0):
        """Require sign * row(x) >= -slack/D. Only round outwards."""
        lo, hi = self.lo, self.hi
        budget = slack
        missing = None
        for j, v in row.items():
            if v:
                c = sign * v
                x = hi[j] if c > 0 else lo[j]
                if x is None:
                    if missing is not None:
                        return
                    missing = j
                else:
                    budget += x * c
        if missing is not None:
            j = missing
            c = sign * row[j]
            if c > 0:
                x = (-budget) // c
                if lo[j] is None or x > lo[j]:
                    lo[j] = x
            else:
                x = -(budget // c)
                if hi[j] is None or x < hi[j]:
                    hi[j] = x
            return
        if budget < 0:
            raise ValueError("contradictory scalar bound")
        for j, v in row.items():
            c = sign * v
            if c > 0:
                x = hi[j] + (-budget) // c
                if lo[j] is None or x > lo[j]:
                    lo[j] = x
            elif c < 0:
                x = lo[j] - budget // c
                if hi[j] is None or x < hi[j]:
                    hi[j] = x

    def sweep(self):
        for row in self.s.pos:
            self.tighten(row)
        for row in self.s.eq:
            self.tighten(row)
            self.tighten(row, -1)
        for block in self.s.blocks:
            bounds = []
            for i, line in enumerate(block):
                self.tighten(line[i])
                a = self.upper(line[i])
                for j, b in enumerate(bounds):
                    if a == 0 or b == 0:
                        slack = 0
                    elif a is None or b is None:
                        continue
                    else:
                        slack = 1 + isqrt(a * b - 1)
                    self.tighten(line[j], 1, slack)
                    self.tighten(line[j], -1, slack)
                bounds.append(a)
        if any(x is not None and y is not None and x > y for x, y in zip(self.lo, self.hi)):
            raise ValueError("empty interval")

    def refine(self, rounds):
        for _ in range(rounds):
            old = (self.lo.copy(), self.hi.copy())
            self.sweep()
            if old == (self.lo, self.hi):
                break

    def zeros(self):
        return [j for j, (x, y) in enumerate(zip(self.lo, self.hi)) if x == 0 == y]
