"""Read the sparse certificate and reconstruct the integer linear functional.

Does not import the generating model, its verifier, filter or interval code.
"""

import gzip
import json
from math import isqrt

from pair_types import admitted, diagrams, orbit, two_forced_leaves


def require(condition, payload):
    if not condition:
        raise ValueError(payload)


def unique(items):
    result = dict(items)
    require(len(items) == len(result), "duplicate object key")
    return result


def read_certificate(file):
    with gzip.open(file, "rt", encoding="ascii") as f:
        return json.load(f, object_pairs_hook=unique)


def indices(table, size, forbidden):
    require(type(table) is dict, "expected sparse dictionary")
    for key, value in table.items():
        i = int(key)
        require(key == str(i) and 0 <= i < size and i not in forbidden, key)
        yield i, value


def exclusions(s):
    # This is intentionally a *positive* identification of the permitted Q row.
    q = {0: 81, s.ids["four", "sum", "Q"]: -128}
    disabled = {"eq": set(), "pos": set(), "blocks": set()}
    for i, (src, lineno) in enumerate(s.origins["pos"]):
        if src == "coupled.py" and 158 <= lineno <= 163 and s.pos[i] != q:
            disabled["pos"].add(i)
        if src == "fastcancel.py" and lineno != 55:
            disabled["pos"].add(i)
    for i, (src, lineno) in enumerate(s.origins["blocks"]):
        if src == "pencil.py" and lineno not in (90, 91, 94):
            disabled["blocks"].add(i)
    require([len(disabled[t]) for t in ("eq", "pos", "blocks")] == [0, 45, 2], disabled)
    return disabled


def dot(s, cert, disabled, *, counting=False):
    """For each column form its contribution to tr(L^T G L) over the integers."""
    result = [0] * len(s.ids)

    def accumulate(row, weight):
        if weight:
            for j, a in row.items():
                result[j] += weight * a

    for name, kind in [("equalities", "eq"), ("nonnegative", "pos")]:
        table = getattr(s, kind)
        for i, weight in indices(cert[name], len(table), disabled[kind]):
            require(type(weight) is int and (kind == "eq" or weight >= 0), (kind, i))
            accumulate(table[i], weight)
    if counting:
        require(set(cert) == {"equalities", "nonnegative"}, "unknown counting key")
        return result
    for idx, L in indices(cert["factors"], len(s.blocks), disabled["blocks"]):
        G = s.blocks[idx]
        n = len(G)
        require(type(L) is list and len(L) == n, idx)
        for i, row in enumerate(L):
            require(
                type(row) is list and len(row) == i + 1 and all(type(y) is int for y in row),
                (idx, i),
            )
        # Row outer products with the zero-extended lower triangle. Visit BOTH
        # halves, so no need for conventions about doubling off-diagonals.
        for j in range(n):
            col = [(k, L[k][j]) for k in range(j, n) if L[k][j]]
            for k, x in col:
                for h, y in col:
                    if G[k][h]:
                        accumulate(G[k][h], x * y)
    return result


def filter_pairs(s, case, cert, disabled):
    require(case in ("leaf", "noleaf"), case)
    fields = {"equalities", "nonnegative", "factors"}
    require(
        set(cert) == (fields | {"counting"} if case == "leaf" else fields), "certificate fields"
    )
    freq = {orbit(k[0]): i for k, i in s.ids.items() if isinstance(k[0], tuple) and k[1] == "r"}
    require(len(freq) == 4924, "incomplete frequency table")
    allowed = {freq[orbit(t)] for t in admitted(leaf=case == "leaf")}
    print("allowed initially", len(allowed), flush=True)
    if case == "leaf":
        # Drop only the terms that are already structurally zero.
        weight = dot(s, cert["counting"], disabled, counting=True)
        for i, z in enumerate(weight):
            if z:
                require(i in freq.values() and (i not in allowed or z < 0), ("counting", i, z))
        forbidden = {freq[orbit(t)] for t in admitted() if two_forced_leaves(t)}
        require(
            len(forbidden) == 25 and forbidden == {i for i, z in enumerate(weight) if z},
            "hand proof and counting certificate disagree",
        )
        allowed -= forbidden
        print("after counting", len(allowed), flush=True)
    return {t for t in diagrams() if freq[orbit(t)] in allowed}


def all_rows(s, disabled):
    """Emit every allowed condition, using only PSD principal minors of order <=2."""
    for name in ("pos", "eq", "blocks"):
        for i, row in enumerate(getattr(s, name)):
            if i in disabled[name]:
                continue
            if name == "blocks":
                for j, line in enumerate(row):
                    require(len(line) == len(row), ("square", i, j))
                    yield line[j], False, None
                    for k in range(j):
                        require(line[k] == row[k][j], ("symmetric", i, j, k))
                        if line[k]:
                            yield line[k], True, (line[j], row[k][k])
            else:
                yield row, name == "eq", None


def impossible(s, allowed):
    # Edge_comm entries use only degrees. Check every possible oriented record.
    edges = set()
    for k in allowed:
        if k[1]:
            d, h, _ = diagrams()[k]
            edges.add(tuple(sorted((d, h))))
    zero = set()
    for k, i in s.ids.items():
        if isinstance(k[0], tuple) and k[0] not in allowed:
            zero.add(i)
        if k[:2] == ("four", "edge_comm") and k[2:4] not in edges:
            zero.add(i)
    return zero


def collapse(s, disabled, zero):
    # First derive single-variable signs. Then prove vanishing by
    # nonpositive scalar sums, or the null row of a PSD matrix.
    positive = {0}
    negative = set()
    forms = []
    minors = []

    def compact(row):
        return [(i, c) for i, c in row.items() if c and i not in zero]

    for row, both, diag in all_rows(s, disabled):
        require(
            all(type(j) is int and 0 <= j < len(s.ids) and type(c) is int for j, c in row.items()),
            "bad model coefficient",
        )
        q = compact(row)
        if not q:
            continue
        if diag:
            minors.append((q, [compact(z) for z in diag]))
        else:
            if len(q) == 1:
                i, c = q[0]
                (positive if c > 0 else negative).add(i)
            forms.append((q, both))
    while True:
        old = len(zero)
        todo = []
        for q, both in forms:
            live = [(i, c) for i, c in q if i not in zero]
            if not live:
                continue
            if (
                both
                and len(live) == 1
                or all(i in (negative if c > 0 else positive) for i, c in live)
                or both
                and all(i in (positive if c > 0 else negative) for i, c in live)
            ):
                zero.update(i for i, c in live)
            else:
                todo.append((live, both))
        forms = todo
        newminors = []
        for q, dd in minors:
            if any(all(i in zero for i, c in r) for r in dd):
                forms.append((q, True))
            elif any(i not in zero for i, c in q):
                newminors.append((q, dd))
        if old == len(zero) and len(newminors) == len(minors):
            break
        minors = newminors
    require(0 not in zero, "constant vanished")
    return forms, minors


def box(s, zero, forms, minors, v, rounds=22):
    """Bound the residual in units of 10^-24. The two halves bound x and
    -x from above. None means positive infinity.
    """
    scale = 10**24
    n = len(s.ids)
    upper = [None] * (2 * n)
    for i in zero:
        upper[i] = upper[n + i] = 0
    upper[0], upper[n] = scale, -scale
    for k, i in s.ids.items():
        if isinstance(k[0], tuple) and k[1] == "r" and i not in zero:
            upper[i], upper[n + i] = scale, 0

    def terms(row, sign=1):
        return [(i if sign * c > 0 else i + n, abs(c)) for i, c in row if c and i not in zero]

    def bound(row):
        acc = 0
        for i, c in row:
            if upper[i] is None:
                return None
            acc += upper[i] * c
        return acc

    def enforce(row, offset):
        # sum(row) >= -offset. Bound each *opposite* sign by the most
        # optimistic contribution of all other summands.
        missing = None
        total = offset
        for i, c in row:
            if upper[i] is None:
                if missing is not None:
                    return
                missing = (i, c)
            else:
                total += upper[i] * c
        for i, c in row if missing is None else [missing]:
            other = total if missing else total - c * upper[i]
            j = i + n if i < n else i - n
            # Ceiling division also when the numerator is negative.
            cap = -((-other) // c)
            if upper[j] is None or cap < upper[j]:
                upper[j] = cap

    linear = [terms(q, k) for q, both in forms for k in ((1, -1) if both else (1,))]
    pairs = [(terms(a), terms(b), terms(q), terms(q, -1)) for q, (a, b) in minors]
    want = terms(enumerate(v))
    for iteration in range(1, rounds + 1):
        for row in linear:
            enforce(row, 0)
        for a, b, x, y in pairs:
            l, r = bound(a), bound(b)
            if l == 0 or r == 0:
                t = 0
            elif l is None or r is None:
                continue
            else:
                require(l > 0 and r > 0, ("negative diagonal", l, r))
                t = isqrt(l * r)
                t += int(t * t < l * r)
            enforce(x, t)
            enforce(y, t)
        require(
            all(a is None or b is None or a + b >= 0 for a, b in zip(upper, upper[n:])),
            "interval contradiction",
        )
        result = bound(want)
        print("pass", iteration, "unbounded sides", upper.count(None), "upper", result, flush=True)
        if result is not None and result < 0:
            return scale, result, iteration
    raise ValueError("No verified separation")


def verify(s, file, case):
    require(set(s.ids.values()) == set(range(len(s.ids))), "wire labels are not bijective")
    cert = read_certificate(file)
    disabled = exclusions(s)
    require(s.ids["moment", (), (), ()] == 0 and len(s.ids) == 152959, "unexpected model")
    print(case, "multipliers", *(len(cert[k]) for k in ("equalities", "nonnegative", "factors")))
    allowed = filter_pairs(s, case, cert, disabled)
    v = dot(s, cert, disabled)
    require(v[0] < 0 and all(type(z) is int for z in v), "integer residual")
    print("constant", v[0], flush=True)
    zero = impossible(s, allowed)
    linear, minors = collapse(s, disabled, zero)
    print("forced zeros", len(zero), flush=True)
    scale, result, passes = box(s, zero, linear, minors, v)
    require(result < 0, "no separation")
    print("0 <= %d times the weighted sum <= %d < 0" % (scale, result), flush=True)
    return result


def selftest():
    from types import SimpleNamespace

    blank = dict(eq=set(), pos=set(), blocks=set())
    x = SimpleNamespace(
        ids=[0, 1], eq=[], pos=[{1: 1}], blocks=[[[{0: 1}, {1: 1}], [{1: 1}, {0: 1}]]]
    )

    def test(mat, sign=1):
        return dot(x, dict(factors={"0": mat}, equalities={}, nonnegative={"0": sign}), blank)

    require(test([[3], [-1, 4]]) == [26, -5], "quadratic test")
    for f in (
        lambda: test([[1]]),
        lambda: test([[1], [0, True]]),
        lambda: test([[1], [1, 1]], -1),
        lambda: list(indices({"-1": 1}, 1, set())),
        lambda: list(indices({"1": 1}, 1, {1})),
        lambda: unique([("0", 1), ("0", 2)]),
    ):
        try:
            f()
        except ValueError:
            continue
        raise ValueError("failed to reject malformed input")
