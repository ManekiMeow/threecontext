"""Audit the assembled projection-product model with a formal 30-event complex Gram.

The inputs are indefinite, so this audit checks the entries of all tests by
direct arithmetic with complex projection products, without asserting positivity.
Call the production apply() routines, including assembly of all inputs from pair
profiles. Include a second variant with side degrees one and two. No optimizer.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations

import adjacent_mass
import audit_minimum as sample
import curvature
import edge_commutator
import rootwords
from audit_minimum import CONTEXTS, ONE, averages, cells
from audit_twice import Geometry
from coupled import pair_names
from projections import Projected


def profile(groups, i, j, dest):
    T = cells(groups, i, j)
    n = tuple(tuple(len(T[k, r]) for r in (1, 2, 3)) for k in range(3))
    return (0, dest), ((0, 1),) if j in sample.E[i] else (), n


def degree(i, b, c):
    return len(sample.E[i].intersection(b)), len(sample.E[i].intersection(c))


def build():
    # Keep only observed profiles and the renamings used by Projected.
    s = Projected()
    for groups in permutations(CONTEXTS):
        for i in groups[0]:
            for dest in (0, 1):
                for j in groups[dest]:
                    if i != j:
                        s.profile(*profile(groups, i, j, dest))
    for p in s.rows(1):
        if p.edges:
            s.energy[p.counts] = s.var("energy", p.counts)
    gram, _, freq, energy, _, _ = averages(s)
    vals = {0: Q(1)}

    def assign(f, v):
        if not f:
            assert not v
            return
        ((i, c),) = f.items()
        assert vals.setdefault(i, Q(v, c)) == Q(v, c)

    for k, p in s.pairs.items():
        assign(p.r, Q(freq[k], ONE))
        for i, row in enumerate(p.g):
            for j, x in enumerate(row):
                assign(x, Q(gram[k, i, j], ONE))
    for k, v in s.energy.items():
        assign(v, Q(energy[k], ONE))

    # Test the four additional layers, discarding the pair-system constraints.
    s.eq.clear()
    s.blocks.clear()
    s.pos.clear()
    intervals = [0]
    boundaries = [0]
    curvature.apply(s)
    boundaries.append(len(s.blocks))
    intervals.append(len(s.pos))
    adjacent_mass.apply(s)
    boundaries.append(len(s.blocks))
    intervals.append(len(s.pos))
    entry = rootwords.apply(s, dim=True)
    boundaries.append(len(s.blocks))
    intervals.append(len(s.pos))
    G, N = edge_commutator.apply(s)
    rootwords.link(s, entry, G, N)
    boundaries.append(len(s.blocks))
    intervals.append(len(s.pos))
    return s, vals, boundaries, entry, intervals


def check():
    s, vals, bounds, entry, cuts = build()
    R, I, E = sample.R, sample.I, sample.E
    geo = Geometry(R, I, E, CONTEXTS, ONE)
    # Reserve eight projections in the Gaussian-integer coefficients.
    geo.L = geo.L**4
    scale = sum(R[i][i] for i in CONTEXTS[0])
    mass = [Q(row[i], scale) for i, row in enumerate(R)]
    truth = Counter()
    direct = defaultdict(Counter)
    powers = Counter()
    checks = Counter()
    total = Q(0)

    def numbers(key, xs):
        for j, x in enumerate(xs):
            checks[key, j] += x / 60

    def mul(c, v):
        if type(c) == int:
            return [(i, c * x, c * y) for i, x, y in v]
        num, den = c.numerator, c.denominator
        assert all(x % den == 0 and y % den == 0 for i, x, y in v)
        return [(i, num * (x // den), num * (y // den)) for i, x, y in v]

    vec, proj = geo.vector, geo.project
    for A, B, C in permutations(CONTEXTS):
        ctx = dict(zip("abc", (A, B, C)))
        state = vec(A)
        for i in A:
            p, d = mass[i], degree(i, B, C)
            t = 10 * p
            r = d[::-1]
            g = vec([i])

            # Start with f_i=sqrt(p_i)g_i to avoid irrational coefficients.
            # Divide products by p_i to get the corresponding unit-event forms.
            def ip(x, y, i=i):
                return Q(geo.inner(x, y), R[i][i] * geo.L**4)

            @lru_cache(None)
            def col(w, g=g, ctx=ctx):
                return g if not w else proj(col(w[1:]), ctx[w[0]])

            def record(key, vectors, den, factor=1):
                for a, x in enumerate(vectors):
                    for b, y in enumerate(vectors):
                        direct[key][a, b] += factor * ip(x, y) / den

            def scalar(key, values, den):
                for a, x in enumerate(values):
                    for b, y in enumerate(values):
                        direct[key][a, b] += Q(x * y, den)

            for w in rootwords.words(6):
                powers[d, w] += ip(g, col(w)) / 60
            u, v, au, av, z, w = [col(x) for x in ("b", "c", "ab", "ac", "cb", "bc")]
            V, U = v + mul(-1, av), u + mul(-1, au)
            pg = mul(p, state)
            Sf = mul(2, u + v) + mul(-1, g) + mul(-3, pg)
            H = mul(2, [x for H0 in (A, B, C) for x in proj(Sf, H0)]) + mul(-3, Sf)
            assert ip(g, H) == ip(Sf, Sf) == 1 - 9 * p
            assert ip(H, state) == ip(Sf, state) == 0
            # 10(N - sum_A ||A S^2 A||_F^2), counting each context twice.
            total += 5 * (ip(H, H) - ip(proj(H, A), H))
            c = 1 - 9 * p
            q, q1 = ip(g, u), ip(g, v)
            m, n = [10 * sum(mass[j] for j in set(G) & E[i]) for G in (B, C)]
            scalar(("mass", d), [1, t, m, n, q, q1], 60)

            def phi(x):
                return [a for Z in (A, B, C) for a in proj(x, Z)]

            def sh(x):
                return mul(2, phi(x)) + mul(-3, x)

            def root_check():
                # Direct centred words, using the three spectral inequalities and seven matrix tests.
                L = rootwords.words(3)
                ctr = {x: col(x) + mul(-1, pg) for x in L}
                record(("word0", d), [ctr[x] for x in L], 60, 10)
                L = rootwords.words(2)
                for a, x in enumerate(L):
                    xt = ctr[x]
                    xtF = phi(xt)
                    for b, y in enumerate(L):
                        yt = ctr[y]
                        z1, z2 = ip(xt, yt), ip(xtF, yt)
                        direct["word1", d][a, b] += (410 * z1 - 200 * z2) / 60
                        direct["word2", d][a, b] += (200 * z2 - 150 * z1) / 60
                for l in range(4):
                    if l < 3:
                        L = [["", "ab", "ac"], ["b", "bc"], ["c", "cb"]][l]
                        xs = [col(x) + mul(-1, pg) for x in L]
                        w0, w1 = 10, 10
                    else:
                        xs = [u, v]
                        w0, w1 = sum(d), 1
                    hs = list(map(sh, xs))
                    for a, x in enumerate(xs):
                        for b, y in enumerate(xs):
                            direct["word" + str(3 + l), d][a, b] += (
                                w0 * ip(x, y) - w1 * ip(hs[a], hs[b])
                            ) / 60
                for k, (x, y, h, M) in enumerate([(u, w, d[0], m), (v, z, d[1], n)]):
                    fs = []
                    if h != 1:
                        fs.append(h * ip(x, x) - ip(sh(x), sh(x)))
                    sx = sh(x + mul(-1, pg))
                    fs.extend(
                        [
                            (10 - h) * ip(y, y) - ip(sh(y), sh(y)),
                            (10 * h - 9 * M) * ip(x, x) - 10 * ip(sx, sx),
                        ]
                    )
                    numbers(("words", d, k), fs)

            if d <= r:
                root_check()
                dx, dy = 10 * d[0] - 9 * m, 10 * d[1] - 9 * n
                b1 = 1 - q - q1
                ls = [m * q - t, n * q1 - t, (10 - m - n) * b1 - t]
                for j, h in enumerate([dx, dy][: 1 if d == r else 2]):
                    ls.append(h * (10 - h))
                    for f in [q, q1, b1] if j == 0 else [q1, q, b1]:
                        ls.extend([f * h, f * (10 - h)])
                ls.extend([dx * dy, (10 - dx) * dy])
                numbers(("mass", d), ls)
            truth["d19", "half_second", d] += t**2 / 120
            truth["four", "diag", d] += q**2 / 60
            truth["four", "diag_mix", d] += q * q1 / 60
            truth["four", "mass2", d] += m**2 / (64 * 60)
            truth["four", "mass_mix", d] += m * n / (64 * 60)
            truth["four", "qm", d, 1] += q * m / (8 * 60)
            truth["four", "qm", d, 0] += q * n / (8 * 60)
            truth["four", "C", d] += ip(z, z) / 60
            truth["four", "X", d] += ip(z, w) / 60
            truth["four", "comm_uz", d] += ip(au, z) / 60
            truth["four", "comm_uw", d] += ip(au, w) / 60
            truth["four", "sum", "Q"] += q / 32
            truth["four", "sum", "C"] += ip(z, z) / 32
            truth["four", "fifth"] += ip(w, z) / 64
            delta = au + mul(Q(-1, 4), g) + mul(Q(-3, 4), pg)
            truth["four", "sum", "D"] += ip(delta, delta) / 32
            for key, value in zip(
                ("q", "w", "r", "t", "K", "U", "k", "B"),
                (
                    q,
                    t * q,
                    1,
                    t,
                    ip(au, au),
                    ip(au, av),
                    ip(au, H) - c * q,
                    ip(proj(H, A), H) - c**2,
                ),
            ):
                truth["table", d, key] += Q(value, 60)

            groups = {name: [] for name in all_groups(s, d)} if d <= r else {}
            for dest, L in enumerate((A, B)):
                for j in L:
                    if i == j:
                        continue
                    e = degree(j, A if dest else B, C)
                    tj = 10 * mass[j]
                    if j in E[i]:
                        ub = ip(proj(g, [j]), g)
                        truth["d19", "square", (d, e)] += ub / 600
                        truth["d19", "half_product", (d, e)] += t * tj / 1200
                        if d <= e:
                            record(
                                ("edge_comm", d, e), [proj(x, [j]) for x in (g, pg, U, V, z)], 60
                            )
                        continue
                    a, b = [len(set(X) & E[i] & E[j]) for X in (B, C)]
                    h = (a, b) if not dest else (b,)
                    if not dest and d <= r:
                        groups[((min(2, a), min(2, b)), a == d[0], b == d[1])].append(j)
                    label = (tuple(sorted((d, e))), h)
                    if d > e or (not dest and (tuple(sorted((r, e[::-1]))), h[::-1]) < label):
                        continue
                    key = dest, label
                    den = 60 * (9 + dest)
                    truth["four", "product", key] += t * tj / (2 * den)
                    bu, cv = proj(u, [j]), proj(v, [j])
                    truth["four", "norm", key, 0] += (
                        ip(cv if dest else bu, cv if dest else bu) / den
                    )
                    if dest:
                        continue
                    truth["four", "norm", key, 1] += ip(cv, cv) / den
                    truth["four", "mix", key] += ip(bu, cv) / den
                    hy = proj(H, [j])
                    truth["four", "path_norm", key] += ip(hy, hy) / den
                    truth["four", "path_mix", key, 0] += ip(hy, bu) / den
                    truth["four", "path_mix", key, 1] += ip(hy, cv) / den
                    base = 16 - 9 * (t + tj)
                    checks[("curve", key), 0] += 100 * (c * (1 - 9 * mass[j]) - ip(hy, hy)) / den
                    for cnt, x in enumerate((w, z)):
                        checks[("curve", key), 1 + cnt] += (base + 54 * t * ip(vec([j]), x)) / den
                    direct["curve2", key][0, 0] += 10 * t * (1 - 9 * mass[j]) / den
                    direct["curve2", key][1, 1] += 10 * tj * (1 - 9 * p) / den
                    direct["curve2", key][0, 1] += 10 * ip(mul(t, vec([j])), hy) / den
                    direct["curve2", key][1, 0] = direct["curve2", key][0, 1]
                    record(("curve4", key), [mul(t, vec([j])), bu, cv, hy], den, 10)
            if d <= r:
                record(
                    ("words", d),
                    [proj(x, set(A) - {i}) for x in [u, v, z, w]]
                    + [mul(t, vec(J)) for J in groups.values()],
                    60,
                )

            def rem(x):
                return x + mul(-1, proj(x, E[i]))

            def outside(x):
                return x + mul(-1, proj(x, B))

            record(("rem", d), [rem(x) for x in [g, pg, U, V, z, w]], 60, 10)
            record(("outside", d), [outside(x) for x in [g, v, U, V, z]], 60, 10)
            record(("nonedge_comm", d), [proj(x, set(B) - E[i]) for x in [w, pg, U, V, z]], 60)
    for name, idx in s.ids.items():
        if idx in vals:
            continue
        if name[:2] == ("four", "word"):
            v = powers[name[2:]]
        elif name[:2] in [("four", "edge_comm"), ("four", "nonedge_comm")]:
            v = direct[name[1:-2]][name[-2:]]
        else:
            assert name in truth, name
            v = truth[name]
        vals[idx] = v

    def val(form):
        return sum(c * vals[i] for i, c in form.items())

    def check_cut(j, key, ix):
        actual, expected = val(s.pos[j]), checks[key, ix]
        assert actual == expected, (j, key, ix, actual, expected)

    for i, eq in enumerate(s.eq):
        assert val(eq) == 0, (i, val(eq))
    for (d, name), v in powers.items():
        assert val(entry(d, name)) == v, (d, name)
    for label, tab in zip(("q", "w", "r", "t", "K", "U", "k", "B"), curvature.tables(s)):
        for d, v in tab.items():
            assert val(v) == truth["table", d, label], (d, label)
    called = 0

    def test(index, key, perm=None, factor=1):
        nonlocal called
        block = s.blocks[index]
        order = list(range(len(block))) if perm is None else perm
        assert len(order) == len(block)
        for a, row in enumerate(block):
            for b, item in enumerate(row):
                target = factor * direct[key][order[a], order[b]]
                assert val(item) == target, (index, key, a, b, val(item), target)
        called += 1

    seen = set()
    for row in s.rows(0):
        label, flip = pair_names(row, 0)
        key = 0, label
        if key in seen:
            continue
        seen.add(key)
        j = 2 * len(seen) - 2
        # Indices change under endpoint reversal and the exchange of B and C.
        da, db = row.degree(), row.degree(1)
        reverse = da[::-1] > db[::-1] if flip else da > db
        test(j, ("curve2", key), [1, 0] if reverse else [0, 1])
        a, b = label[1]
        perm = (
            ([0] + ([2] if b else []) + ([1] if a else []) + [3])
            if flip
            else ([0] + ([1] if a else []) + ([2] if b else []) + [3])
        )
        test(j + 1, ("curve4", key), perm)
        j = 3 * len(seen) - 3
        swap = int(flip != reverse)
        check_cut(j, ("curve", key), 0)
        check_cut(j + 1, ("curve", key), 2 - swap)
        check_cut(j + 2, ("curve", key), 1 + swap)
    assert 2 * len(seen) == bounds[1]
    assert cuts[1] == 3 * len(seen) + 1
    assert val(s.pos[cuts[1] - 1]) == total, (val(s.pos[cuts[1] - 1]), total)
    degrees = sorted({row.degree() for row in s.rows(0)})
    ordered = [d for d in degrees if d <= d[::-1]]
    lo, hi = cuts[1:3]
    for j, d in enumerate(ordered):
        for i in range(7):
            test(bounds[2] + 7 * j + i, ("word" + str(i), d))
        for i in range(12 if d == d[::-1] else 19):
            check_cut(lo, ("mass", d), i)
            lo += 1
        for k, dx in enumerate(d):
            for i in range(2 if dx == 1 else 3):
                check_cut(hi, ("words", d, k), i)
                hi += 1
        test(bounds[1] + j, ("mass", d))
        test(bounds[3] - len(ordered) + j, ("words", d))
    assert lo == cuts[2] and hi == cuts[3] == cuts[4]
    assert bounds[2] == bounds[1] + len(ordered)
    keys = sorted(k for k in direct if k[0] == "edge_comm")
    for d in degrees:
        if d <= d[::-1]:
            keys.append(("rem", d))
        keys.extend([("nonedge_comm", d), ("outside", d)])
    assert bounds[4] == bounds[3] + len(keys)
    for j, key in enumerate(keys):
        test(bounds[3] + j, key, factor=10 if key[0].endswith("_comm") else 1)
    assert called == len(s.blocks)
    print(
        "Formal complex test, min degree",
        f"{min(degrees)[0]},",
        len(s.eq),
        "equations,",
        len(powers),
        "words,",
        called,
        "blocks,",
        len(s.pos),
        "scalar cuts checked",
    )


def all_groups(s, d):
    return dict.fromkeys(
        (tuple(min(m[2], 2) for m in p.counts[1:]), *(not m[0] for m in p.counts[1:]))
        for p in s.rows(0, d)
    )


def with_low_degrees():
    # A small deterministic variant. Remove three neighbours and recompute
    # the formal Gram by the same tree elimination. Restore the original
    # sample in case other checks use it in the same interpreter.
    saved = sample.E, sample.DEGREES, sample.R, sample.I
    try:
        sample.E = [x.copy() for x in sample.E]
        for j in (27, 28, 29):
            sample.E[0].remove(j)
            sample.E[j].remove(0)
        sample.DEGREES = sorted({degree(i, B, C) for A, B, C in permutations(CONTEXTS) for i in A})
        sample.R, sample.I = sample.trial()
        check()
    finally:
        sample.E, sample.DEGREES, sample.R, sample.I = saved


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    check()
    with_low_degrees()
