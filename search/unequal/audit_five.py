"""Independent integer and interval replay of one joint degree-five test.

The shared model includes all specified branch restrictions. The default check
always uses intervals. Add --both to also require the absolute bound ten.
See AUDIT_FIVE.md for the independence boundary and sample commands.
"""

import gzip
import json
from math import isqrt
from pathlib import Path


def unique(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("duplicate key")
    return obj


def expand(s, cert):
    """Accumulate each column's quadratic form over all ordered index pairs."""
    n = len(s.ids)

    def validate(row):
        for j, a in row.items():
            if type(j) is not int or not 0 <= j < n or type(a) is not int:
                raise ValueError("invalid input coefficient")

    def array(data, length):
        if type(data) is not list or len(data) != length:
            raise ValueError("invalid array or length")

    validate(s.one)
    if s.one != {0: 1} or sorted(s.ids.values()) != list(range(n)):
        raise ValueError("coordinate indexing")
    if type(cert) is not dict or set(cert) != {"equalities", "nonnegative", "factors"}:
        raise ValueError("certificate keys")
    out = [0] * n
    for tag, rows in (("equalities", s.eq), ("nonnegative", s.pos)):
        array(cert[tag], len(rows))
        for weight, row in zip(cert[tag], rows, strict=True):
            if type(weight) is not int or (tag == "nonnegative" and weight < 0):
                raise ValueError("invalid scalar weight")
            validate(row)
            for j, a in row.items():
                out[j] += weight * a

    array(cert["factors"], len(s.blocks))
    for lower, block in zip(cert["factors"], s.blocks, strict=True):
        d = len(block)
        array(lower, d)
        if any(len(row) != d for row in block):
            raise ValueError("nonsquare block")
        for i, row in enumerate(block):
            array(lower[i], i + 1)
            if any(type(x) is not int for x in lower[i]):
                raise ValueError("noninteger factor")
            for j, entry in enumerate(row):
                validate(entry)
                if j < i and entry != block[j][i]:
                    raise ValueError("asymmetric block")
        for k in range(d):
            v = [(i, lower[i][k]) for i in range(k, d) if lower[i][k]]
            for i, x in v:
                for j, y in v:
                    weight = x * y
                    for t, a in block[i][j].items():
                        out[t] += weight * a
    return out


class Supports:
    """h[0][j], h[1][j] bound D*x_j and -D*x_j above. None is +infinity."""

    D = 2**50

    def __init__(self, n):
        self.h = ([self.D] + [None] * (n - 1), [-self.D] + [None] * (n - 1))

    def maximum(self, entries):
        total = 0
        for j, a in entries:
            if a:
                cap = self.h[a < 0][j]
                if cap is None:
                    return None
                total += abs(a) * cap
        return total

    def restrict(self, row, sign=1, slack=0):
        """Require D * sign * row(x) + slack >= 0. Isolate each nonzero term."""
        # Prefix and suffix sums excluding that term avoid subtracting infinity.
        stack = []
        prefix = slack
        for j, a in row.items():
            if not a:
                continue
            neg = sign * a < 0
            w = abs(a)
            cap = self.h[neg][j]
            contribution = None if cap is None else w * cap
            stack.append((j, w, neg, prefix, contribution))
            if prefix is not None:
                prefix = None if cap is None else prefix + contribution
        if prefix is not None and prefix < 0:
            raise ValueError("inconsistent scalar inequality")

        suffix = 0
        for j, w, neg, before, contribution in reversed(stack):
            if before is not None:
                q, r = divmod(before + suffix, w)
                bound = q + int(r != 0)
                old = self.h[not neg][j]
                if old is None or old > bound:
                    self.h[not neg][j] = bound
            if contribution is None:
                break
            suffix += contribution

    def sweep(self, s):
        for row in s.pos:
            self.restrict(row)
        for row in s.eq:
            self.restrict(row)
            self.restrict(row, -1)
        for block in s.blocks:
            caps = []
            for i, row in enumerate(block):
                self.restrict(row[i])
                u = self.maximum(row[i].items())
                for j, v in enumerate(caps):
                    if u == 0 or v == 0:
                        z = 0
                    elif u is None or v is None:
                        continue
                    else:
                        root = isqrt(u * v)
                        z = root + int(root * root < u * v)
                    self.restrict(row[j], 1, z)
                    self.restrict(row[j], -1, z)
                caps.append(u)
        if any(x + y < 0 for x, y in zip(*self.h, strict=True) if None not in (x, y)):
            raise ValueError("empty coordinate interval")

    def zeros(self):
        return sum(x == y == 0 for x, y in zip(*self.h, strict=True))


def compare_to_original(s, cert, coeff, supports, upper):
    """Optional differential test after independently computing the answer."""
    from joint_five_check import Bounds, residual

    c, r = residual(s, cert)
    if coeff != [c] + [r.get(j, 0) for j in range(1, len(coeff))]:
        raise ValueError("coefficient mismatch")
    reference = Bounds(s)
    reference.refine(4)
    if reference.D != supports.D or reference.hi != supports.h[0]:
        raise ValueError("upper endpoint mismatch")
    if reference.lo != [-x if x is not None else None for x in supports.h[1]]:
        raise ValueError("lower endpoint mismatch")
    residual_upper = reference.upper(r)
    if residual_upper is None or c * reference.D + residual_upper != upper:
        raise ValueError("final interval estimate mismatch")


def replay(s, cert, *, both=False, compare=False):
    coeff = expand(s, cert)
    bounds = Supports(len(coeff))
    for _ in range(4):
        bounds.sweep(s)
    upper = bounds.maximum(enumerate(coeff))
    if upper is None or upper >= 0:
        raise ValueError(f"no strict interval bound ({upper})")
    c = coeff[0]
    error = 10 * sum(map(abs, coeff[1:]))
    if both and c + error >= 0:
        raise ValueError(f"no strict absolute bound ({c + error})")
    if compare:
        compare_to_original(s, cert, coeff, bounds, upper)
    return c, error, bounds.zeros(), upper


def main():
    import joint_five
    from joint_five_check import counts, finish, parse

    p = parse()
    p.description = __doc__
    p.add_argument("--file", type=Path)
    p.add_argument("--both", action="store_true", help="also require separation using |x| <= 10")
    p.add_argument("--compare", action="store_true", help="compare all coefficients and endpoints")
    args = p.parse_args()
    if not __debug__:
        p.error("the shared model requires assertions")
    path = args.file or Path(__file__).with_name(f"joint_five_{args.case}.json.gz")
    s = joint_five.model(args.case, counts(args), args.edges)
    finish(s, args)
    if s.context_sizes != (10, 10, 11):
        raise ValueError("expected contexts of sizes (10,10,11)")
    with gzip.open(path, "rt", encoding="utf-8") as f:
        cert = json.load(f, object_pairs_hook=unique)
    c, err, zeros, upper = replay(s, cert, both=args.both, compare=args.compare)
    print(args.case, "fixed counts", counts(args), "fixed contacts", args.edges)
    print(len(s.ids), "variables,", len(s.blocks), "PSD blocks,", zeros, "zeros")
    print(
        f"D = {Supports.D}, D times weighted sum <= {c * Supports.D} + {upper - c * Supports.D} = {upper} < 0"
    )
    if args.both:
        print(f"Absolute bound ten gives {c} + {err} = {c + err} < 0")
    if args.compare:
        print("All residual coefficients, interval endpoints and the final bound agree.")


if __name__ == "__main__":
    main()
