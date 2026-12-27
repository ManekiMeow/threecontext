"""Independently expand the new rows in note 127 and check their coefficients."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import groupby, pairwise, product

from model import Form, total


def canon(form):
    return tuple(sorted((i, x) for i, x in form.items() if x))


def cap(d, new=True):
    # Reconstruct the enhanced pointwise bounds directly.
    a, b = sorted(d)
    if a == 1:
        return (10, 33) if new else (2, 5)
    if new and a == 2 and b != 7:
        return (5, 6)
    if (a, b) == (2, 7):
        return 5, 9
    x, y = {
        (2, 2): (2, 2),
        (2, 3): (2, 3),
        (2, 4): (2, F(7, 2)),
        (2, 5): (2, 4),
        (2, 6): (2, 5),
        (3, 5): (F(5, 2), 4),
        (4, 5): (3, 4),
        (3, 6): (2, 5),
    }.get((a, b), (3, 3))
    d, e, f = F(x, 9), F(y, 9), F(9 - x - y, 9)
    return (10 / (1 / d + 1 / e + 1 / f)).as_integer_ratio()


def audit(s):
    pos = Counter(canon(x) for x in s.pos)
    eq = Counter(canon(x) for x in s.eq)
    dupe = Counter()

    def test(form, kind, positive=True):
        assert (pos if positive else eq)[canon(form)], (kind, form)
        dupe[kind] += 1

    def var(*key):
        return Form({s.ids[key]: 1})

    seen = set()
    # Independently derive orbits and normalized first and second degree moments.
    mass, t, q, tq, K, U = (defaultdict(Form) for _ in range(6))
    counts, classes, signatures = {}, {}, {}
    for (colours, edge, profile), p in s.pairs.items():
        dest = colours[1]
        assert p.counts == profile and p.colours == colours and p.edges == edge
        da, db = [
            tuple(
                profile[u][r] + profile[u][2] + int(bool(edge) and u == colours[1 - r])
                for u in range(3)
                if u != colours[r]
            )
            for r in range(2)
        ]
        assert (da, db) == (p.degree(0), p.degree(1))
        if edge:
            assert dest == 1 and profile[2][2] == 0
            key = tuple(sorted((da, db)))
        else:

            def sig(rev, da=da, db=db, dest=dest, profile=profile):
                d, e = (da[::-1], db[::-1]) if rev else (da, db)
                sides = (2,) if dest else ((2, 1) if rev else (1, 2))
                return (tuple(sorted((d, e))), tuple(profile[u][2] for u in sides))

            key = dest, min(sig(False), sig(True)) if not dest else sig(False)
        signature = bool(edge), key

        # A given condensed label must determine the full pair data up to exchange.
        def rename(z, r, dest=dest, profile=profile):
            sides = (1, 0, 2) if dest and r else ((0, 2, 1) if z else (0, 1, 2))
            return tuple(tuple(profile[u][k] for k in (r, 1 - r, 2)) for u in sides)

        prof = min(rename(z, r) for z in range(2 - dest) for r in (0, 1))
        assert signatures.setdefault(signature, prof) == prof
        assert classes.setdefault((bool(edge), dest, prof), key) == key
        assert counts.setdefault(signature, canon(p.r)) == canon(p.r)
        if not dest:
            mass[da].add(p.r)
            t[da].add(p.g[1][1])
        u, v = cap(da)
        if min(da) < 3:
            test(u * p.r - v * p.g[1][1], "cap individual pair")
        # 100 delta_i delta_j and 100 |S_ij|² from the Gram of 10 sqrt(p_i p_j)
        # and either G_ij (edge) or all remaining common-neighbour transfers.
        if edge:
            prod = 2 * var("d19", "half_product", key)
            square = var("d19", "square", key)
            energy = var("energy", profile)
            assert energy == s.energy[profile]
            q[da].add(square, 10)
            tq[da].add(energy, 10)
            terms = [(-3, 10)]
            gram = [[prod, p.g[1][2]], [p.g[1][2], square]]
            for fresh in (True, False):
                if fresh and min(da) >= 3:
                    continue
                k, l = cap(da, fresh)
                label = "new" if fresh else "original"
                test(k * square - l * energy, label + " edge energy")
                test(k * p.g[2][2] - l * prod, label + " edge product")
            if da[0] == 2 and da[1] <= 5:
                x, y = F(2, 9), F({2: 2, 3: 3, 4: F(7, 2), 5: 4}[da[1]], 9)
                z = 1 - x - y
                pmax = 1 / (1 / x + 1 / y + 1 / z)
                a, b = (10 * pmax).as_integer_ratio()
                k, l = (pmax * pmax * (1 / (x * x) - 1 / (z * z))).as_integer_ratio()
                rev = rename(0, 1)
                test(
                    9 * l * (a * square - b * energy)
                    - b * k * (10 * square - 9 * var("energy", rev)),
                    "original tangent",
                )
        else:
            prod = 2 * var("four", "product", key)
            # Pull actual common-cell matrix entries for inner products. Unique
            # cells outside the common list have no support on the other root.
            gram = [[prod]]
            for side in range(1 + dest, 3):
                if not profile[side][2]:
                    continue
                ix = p.projections[0, side, 3]
                st = p.g[2][ix]
                if dest:
                    ix = 0
                else:
                    ix = int(sig(side == 2) != key[1])
                square = var("four", "norm", key, ix)
                col = [st]
                if len(gram) > 1:
                    col.append(var("four", "mix", key))
                for row, x in zip(gram, col):
                    row.append(x)
                gram.append(col + [square])
                if not dest and side == 1:
                    K[da].add(square, 9)
                    if profile[2][2]:
                        U[da].add(var("four", "mix", key), 9)
            terms = [(-3,) + (20,) * (len(gram) - 1)]
            if signature not in seen:
                k, l = cap(db)
                test(
                    v * l * prod - v * k * p.g[1][1] - u * l * p.g[2][2] + u * k * p.r,
                    "new coupled cross",
                )
                test(u * p.g[2][2] - v * prod, "new coupled endpoint")
                test(k * p.g[1][1] - l * prod, "new coupled endpoint")
        dd = 100 * p.r - 90 * (p.g[1][1] + p.g[2][2]) + 81 * prod
        ss = total(a * b * x for t0 in terms for a, row in zip(t0, gram) for b, x in zip(t0, row))
        if signature not in seen:
            test(dd - ss, "radial edge" if edge else "radial cross" if dest else "radial same")
            seen.add(signature)
    assert set(q) == set(mass)
    for d in q:
        K[d].add(var("four", "diag", d))
        U[d].add(var("four", "diag_mix", min(d, d[::-1])))

    @lru_cache(None)
    def diag(d, w):
        w = "".join(k for k, _ in groupby(w)).strip("a")
        swapped = w.translate(str.maketrans("bc", "cb"))
        d, w = min((d, w), (d, w[::-1]), (d[::-1], swapped), (d[::-1], swapped[::-1]))
        if not w:
            return mass[d]
        if w == "bc":
            return Form()
        if w == "b":
            return q[d]
        if w == "c":
            return q[d[::-1]]
        if w == "bab":
            return K[d]
        if w == "cac":
            return K[d[::-1]]
        if w == "bac":
            return U[d]
        if w == "bcb":
            return var("four", "C", d)
        if w == "cbc":
            return var("four", "C", d[::-1])
        if w == "bcbc":
            return var("four", "X", d)
        return var("four", "word", d, w)

    for d in sorted(q):
        e = d[::-1]
        if e < d:
            continue
        X = q[d] + q[e]
        Y = tq[d] + tq[e]
        D = var("four", "diag", d) + var("four", "diag", e) + 2 * var("four", "diag_mix", d)
        h = 2 * var("d19", "half_second", d)
        gram = [[mass[d], t[d], X], [t[d], h, Y], [X, Y, D]]

        def bil(x, y, gram=gram):
            return total(a * b * g for a, row in zip(x, gram) for b, g in zip(y, row))

        one, prob, delta, ss = (1, 0, 0), (0, 1, 0), (10, -9, 0), (-10, -3, 20)
        test(bil(delta, delta) - bil(ss, ss), "radial self")
        a, b = cap(d)
        for k in (-1, 1):
            v = tuple((x + k * y) // 2 for x, y in zip(delta, ss))
            for w in [one, prob, (a, -b, 0)]:
                test(bil(v, w), "root diagonal")
        test(a * t[d] - b * h, "variance19 second")
        for n, z, v in [
            (d[0], q[d], tq[d]),
            (e[0], q[e], tq[e]),
            (11 - sum(d), mass[d] - X, t[d] - Y),
        ]:
            test(a * (10 * n * z - 9 * t[d]) - b * (10 * n * v - 9 * h), "variance19 sector")
        # S³−S = 8 F³−36 F²+52 F−24 on the state complement.
        for n in range(4):
            for left in product("abc", repeat=n):
                if n and (left[0] == "a" or any(a == b for a, b in pairwise(left))):
                    continue
                f = Form()
                for k, coeff in enumerate((-24, 52, -36, 8)):
                    for right in product("abc", repeat=k):
                        f.add(10 * diag(d, "".join(left + right)) - t[d], coeff)
                test(f, "compressed words", False)

    # Spectrum of the 30 by 30 unit-event Gram minus identity.
    spec = [2, 1, 0] + [F(1, 2)] * 16 + [-1] * 11
    q0 = sum(x * x for x in spec)
    h4 = sum(x**4 for x in spec)
    h5 = sum(x**5 for x in spec)
    D, C, Q = [32 * var("four", "sum", c) for c in "DCQ"]
    X = 32 * var("four", "fifth")
    test(Q - q0 * s.one, "spectrum Q", False)
    test(16 * (D + 2 * C) - int(16 * (h4 - F(q0, 2) + F(3, 8))) * s.one, "spectrum D", False)
    test(320 * X - int(32 * h5) * s.one, "spectrum X", False)
    print("Degree classes", len(q), "ordered,", sum(d <= d[::-1] for d in q), "up to reversal.")
    print("Rows checked:", sum(dupe.values()))
    for label, num in dupe.items():
        print(label, num)


if __name__ == "__main__":
    from whole import problem

    audit(problem(involution=True))
