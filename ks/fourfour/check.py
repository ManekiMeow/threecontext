"""Integer check for four specified bases through a four-coordinate root."""

from itertools import permutations, combinations_with_replacement, combinations
from pathlib import Path
from collections import Counter
import gzip, json

ALL = (7, 11, 13, 14, 15)


def code(labels):
    return "".join("%x" % i for i in labels)


def case_name(v):
    labels, mode, high = v
    return mode + code(labels) + ("-" + code(high) if high != ALL else "")


def cases():
    ps = [
        [sum((a >> j & 1) << e[j] for j in range(4)) for a in range(16)]
        for e in permutations(range(4))
    ]
    for v in combinations_with_replacement(range(1, 16), 4):
        if any(tuple(sorted(p[a] for a in v)) < v for p in ps):
            continue
        yield v


def event_types(v):
    labels, high = v
    for s in range(1, 16):
        for m in range(1 << len(labels)):
            if m.bit_count() >= 3 and m not in high:
                continue
            if any(m >> i & 1 and t & s != s for i, t in enumerate(labels)):
                continue
            yield s, m


def forbidden(a, b, labels):
    s, m = a
    t, n = b
    if m & n:  # common membership in an orthogonal set
        return True
    available = s & t
    for j, u in enumerate(labels):
        if not ((m | n) >> j & 1):  # neither type hits slot j
            available &= ~u
    return bool(available)  # a nonorthogonal pair would give a colouring


def basic(labels, project):
    """Return the scalar equations and two linear matrix expressions in the note."""
    types = list(event_types((labels, ALL)))
    n = len(types)
    zero = [[forbidden(a, b, labels) for b in types] for a in types]
    if any(zero[i][j] != zero[j][i] for i in range(n) for j in range(i)):
        raise ValueError("asymmetric edge test")

    index = {}

    def var(key):
        return index.setdefault(key, len(index))

    p = [var(("p", i)) for i in range(n)]
    z = [var(("z", j)) for j in range(4)]

    def X(i, j):
        return var(("X", min(i, j), max(i, j)))

    def Y(i, j):
        return var(("Y", i, j))

    # Each equation is a list of (variable, coefficient) pairs and a right side.
    eq = []
    eq.append(([(v, 1) for v in z], 1))
    eq.append(([(v, 1) for v in p], 1))
    for i, (s, _) in enumerate(types):
        row = [(X(i, j), 1) for j in range(n) if not zero[i][j]]
        eq.append((row + [(p[i], -1)], 0))
        row = [(Y(i, j), 1) for j in range(4) if s >> j & 1]
        eq.append((row + [(p[i], -1)], 0))
    for j in range(4):
        row = [(Y(i, j), 1) for i, (s, _) in enumerate(types) if s >> j & 1]
        eq.append((row + [(z[j], -1)], 0))

    # Dot each constraint with every C type, then with the four q vectors.
    for k, t in enumerate(labels):
        for i, (s, m) in enumerate(types):
            row = [(p[i], 1)] if m >> k & 1 else []
            row += [
                (X(i, j), 1)
                for j, (_, d) in enumerate(types)
                if d >> k & 1 and not zero[i][j]
            ]
            row += [(Y(i, j), -1) for j in range(4) if (s & t) >> j & 1]
            eq.append((row, 0))
        for j in range(4):
            row = [
                (Y(i, j), 2 * ((m >> k) & 1))
                for i, (s, m) in enumerate(types)
                if s >> j & 1
            ]
            if t >> j & 1:
                row.append((z[j], -1))
            eq.append((row, 0))

    # Lower triangles of diag(p)-X and [[2diag(p)+2X, 2Y], [2Y^t, diag(z)]].
    minus, plus = {}, {}
    for i, (s, _) in enumerate(types):
        for j in range(i + 1):
            if not zero[i][j]:
                minus[i, j] = [(X(i, j), -1)]
                plus[i, j] = [(X(i, j), 2)]
        minus.setdefault((i, i), []).append((p[i], 1))
        plus.setdefault((i, i), []).append((p[i], 2))
        for j in range(4):
            if s >> j & 1:
                plus[n + j, i] = [(Y(i, j), 2)]
    for j in range(4):
        plus[n + j, n + j] = [(z[j], 1)]
    blocks = [(n, minus), (n + 4, plus)]
    if not project:
        return n, len(index), eq, blocks
    I = range(4)
    H = range(16)

    def support(m):
        return sum(
            1 << j
            for j in I
            if all(not m >> l & 1 or t >> j & 1 for l, t in enumerate(labels))
        )

    ext = [(support(m), m) for m in H]
    allT = types + ext
    B = range(n + 16)

    def mat(f, indices=I):
        g = {}
        for i, k in enumerate(indices):
            for j, h in enumerate(indices[: i + 1]):
                r = f(k, h)
                if r:
                    g[i, j] = r
        if indices:
            blocks.append((len(indices), g))

    def entry(a, i, j):
        if not (allT[a][0] >> i & 1 and allT[a][0] >> j & 1):
            return []
        return [(var(("G", a, min(i, j), max(i, j))), 1)]

    def root(m, i, j):
        if not (support(m) >> i & 1 and support(m) >> j & 1):
            return []
        return [(var(("D", m, min(i, j), max(i, j))), 1)]

    def E(i, j):
        return [(z[i], 1)] if i == j else []

    def add(r):
        if r:
            eq.append((r, 0))

    def terms(*parts):
        return [(v, h * s) for s, row in parts for a in row for v, h in a]

    for a in B:
        s, m = allT[a]
        mat(lambda i, j: entry(a, i, j), [i for i in I if s >> i & 1])
        for i in I:
            if s >> i & 1:
                add(
                    [v for j in I for v in entry(a, i, j)]
                    + ([(Y(a, i), -1)] if a < n else [])
                )
    for m in H:
        mat(lambda i, j: root(m, i, j), [i for i in I if support(m) >> i & 1])
        for i in I:
            add([v for j in I for v in root(m, i, j)])
    for i in I:
        for j in range(i + 1):
            add(E(i, j) + terms((-1, [entry(a, i, j) for a in B])))
            for l, t in enumerate(labels):
                add(
                    (E(i, j) if t >> i & 1 else [])
                    + terms(
                        (-2, [entry(a, i, j) for a in B if allT[a][1] >> l & 1]),
                        (-1, [root(m, i, j) for m in H if m >> l & 1]),
                    )
                )
    mat(lambda i, j: E(i, j) + terms((-1, [root(m, i, j) for m in H])))
    for p0 in I:
        k = sum(t >> p0 & 1 for t in labels)
        for r in range(k // 2 + 1):
            v = [
                a
                for r0 in [r, k - r]
                for a, (s, m) in enumerate(types)
                if s >> p0 & 1 and m.bit_count() >= r0
            ]
            mat(lambda i, j: E(i, j) + terms((-1, [entry(a, i, j) for a in v])))
    return n, len(index), eq, blocks


def system(v):
    """Return equations and positive semidefinite matrix expressions for these labels."""
    labels, mode, high = v
    if mode in "RQ":
        if high != ALL:
            raise ValueError("unexpected restriction")
        return basic(labels, mode == "Q")
    I = range(4)
    L = range(4)
    H = range(16)

    def mask(m):
        return sum(
            1 << i
            for i in I
            if all(not m >> l & 1 or t >> i & 1 for l, t in enumerate(labels))
        )

    def membership(i):
        return sum(1 << l for l, t in enumerate(labels) if not t >> i & 1)

    base = list(event_types((labels, high)))
    # Append zero-weight types for each exact membership.
    T = base + [(mask(m), m) for m in H]
    n = len(base)
    all_types = range(len(T))
    zero = [
        [
            bool(t[1] & u[1]) or (a < n and b < n and forbidden(t, u, labels))
            for b, u in enumerate(T)
        ]
        for a, t in enumerate(T)
    ]
    idx = {}

    def apply(u, r):
        return sum(((u >> i) & 1) << a for i, a in enumerate(r))

    # Simultaneous permutations of A indices and slots that preserve this pattern.
    perms = []
    for p in permutations(I):
        for r in permutations(L):
            if (
                (mode != "S" or p[0] == 0)
                and sorted(apply(m, r) for m in high) == list(high)
                and all(apply(t, p) == labels[r[l]] for l, t in enumerate(labels))
            ):
                trans = [
                    T.index(
                        (apply(s, p), apply(m, r)),
                        0 if a < n else n,
                        n if a < n else len(T),
                    )
                    for a, (s, m) in enumerate(T)
                ]
                probe = (
                    list(p)
                    + [4 + apply(h, r) for h in H]
                    + [20 + apply(h, r) for h in H]
                )
                perms.append((p, r, trans, probe))

    def flip(i):
        return i if i < 4 else i + 16 if i < 20 else i - 16

    # Identify scalar variables under these permutations and B-C exchange.
    # X is the symmetric matrix between positive B and C class sums.
    values = {}

    def v(e, a, i, j):
        def terms():
            for p, r, t, h in perms:
                if e == "X":
                    yield (0, min(t[i], t[j]), max(t[i], t[j]))
                    continue
                u = t[a] if e == "B" else p[a] if e == "A" else apply(a, r)
                yield (u, min(h[i], h[j]), max(h[i], h[j]))
                if e != "B":
                    yield (u, min(flip(h[i]), flip(h[j])), max(flip(h[i]), flip(h[j])))

        key = (e, a, min(i, j), max(i, j))
        if key in values:
            return values[key]
        k = len(idx)
        idx[key] = k
        for t in terms():
            values[(e,) + t] = k
        return k

    eq = []
    blocks = []

    def add(row, rhs=0):
        if row:
            eq.append((row, rhs))

    def psd(B, f):
        g = {}
        for i, k in enumerate(B):
            for j, l in enumerate(B[: i + 1]):
                r = f(k, l)
                if r:
                    g[i, j] = r
        if B:
            blocks.append((len(B), g))

    def lin(*terms):
        return [(x, s * k) for s, row in terms for x, k in row]

    def gather(rows):
        return [z for r in rows for z in r]

    def X(a, b):
        if zero[a][b]:
            return []
        return [(v("X", 0, a, b), 1)]

    def classes(a):
        """Probe Gram entries projected onto one positive or zero B type."""
        s, m = T[a]
        allowed = [i for i in I if s >> i & 1]
        allowed += [
            20 + h
            for h in H
            if any(t[1] == h and not zero[a][b] for b, t in enumerate(base))
        ]

        # Probes are q_i (0..3), beta_m (4..19), gamma_m (20..35).
        # For a positive type its own beta projects onto the sum of the q projections.
        def coeff(i):
            if 4 <= i < 20:
                return [j for j in I if j in allowed] if a < n and i == m + 4 else []
            return [i] if i in allowed else []

        def row(i, j):
            return [(v("B", a, x, y), 1) for x in coeff(i) for y in coeff(j)]

        psd(allowed, row)
        for i in allowed:
            total = gather(row(i, j) for j in I)
            if a >= n:
                add(total)
            add(lin((1, total), (-1, gather(row(i, 20 + h) for h in H))))
            for l, t in enumerate(labels):
                add(
                    lin(
                        (1, gather(row(i, j) for j in I if t >> j & 1)),
                        (-1, gather(row(i, 20 + h) for h in H if h >> l & 1)),
                        (-int(m >> l & 1), total),
                    )
                )
        # Inner product of the class sum with gamma_h, expressed via X.
        if a < n:
            for h in H:
                add(
                    lin(
                        (1, row(4 + m, 20 + h)),
                        (-1, gather(X(a, b) for b in range(n) if T[b][1] == h)),
                    )
                )
        return row

    B = [classes(a) for a in all_types]

    # Class sums and differences. The plus block also includes the q vectors.
    def phase(a, b, sgn):
        return lin(
            (sgn, X(a, b)), (1, B[a](4 + T[a][1], 4 + T[a][1]) if a == b else [])
        )

    def plus(i, j):
        if i < n:
            return lin((2, phase(i, j, 1)))
        if j < n:
            return lin((2, B[j](4 + T[j][1], i - n)))
        return gather(t(i - n, j - n) for t in B)

    psd(range(n + 4), plus)
    psd(range(n), lambda a, b: phase(a, b, -1))

    P = range(36)

    def support(h):
        return [i + 4 for i in range(32) if not (i % 16) & h]

    def group(tag, h, allowed):
        def row(i, j):
            return [(v(tag, h, i, j), 1)] if i in allowed and j in allowed else []

        psd(allowed, row)
        if tag == "Z":
            for j in allowed:
                add(gather(row(i, j) for i in I))
        return row

    # Project onto the A and D rays grouped by membership and root weight.
    Ar = [group("A", i, [i] + support(membership(i))) for i in I]
    Az = [group("R", h, support(h)) for h in H]
    Dz = [group("Z", h, [i for i in I if mask(h) >> i & 1] + support(h)) for h in H]
    Dw = group("D", 0, P)
    add(gather(Ar[i](i, i) for i in I), 1)
    # All four covers and four specified bases give the same total matrix.
    for i in P:
        for j in range(i + 1):
            R = gather(t(i, j) for t in B)
            C = gather(t(flip(i), flip(j)) for t in B)
            add(lin((-1, R), (1, C)))
            add(lin((-1, R), (1, gather(t(i, j) for t in Ar + Az))))
            add(lin((-1, R), (1, gather(t(i, j) for t in Dz + [Dw]))))
            for l in L:
                Lh = [Ar[k] for k in I if membership(k) >> l & 1] + [
                    q for u in [Dz, Az] for h, q in enumerate(u) if h >> l & 1
                ]
                rv = gather(
                    t(i, j) + t(flip(i), flip(j))
                    for a, t in enumerate(B)
                    if T[a][1] >> l & 1
                )
                add(lin((-1, R), (1, rv), (1, gather(t(i, j) for t in Lh))))

    for i in I:
        k = sum(t >> i & 1 for t in labels)
        for h in range(k // 2 + 1):
            b0 = [
                a for a, (s, m) in enumerate(base) if s >> i & 1 and m.bit_count() >= h
            ]
            c0 = [
                a
                for a, (s, m) in enumerate(base)
                if s >> i & 1 and m.bit_count() >= k - h
            ]

            def extra(j, l):
                return lin(
                    (1, gather(t(j, l) for t in B)),
                    (-1, gather(B[a](j, l) for a in b0)),
                    (-1, gather(B[a](flip(j), flip(l)) for a in c0)),
                )

            psd(P, extra)

    if mode in "CS":
        # q_i projected onto every cover split by membership and activity
        # positive B (0), invisible B (1), positive C (2), invisible C (3), D0 (4), root (5)
        # In mode S also split positive classes by whether they see a_0.
        # This adds a marker bit 16 above the four membership bits.
        def bt(a):
            return (
                int(a >= n),
                T[a][1] + (16 if mode == "S" and a < n and T[a][0] & 1 else 0),
            )

        K = range(32 if mode == "S" else 16)
        BG = {
            (g, m, i): [a for a in all_types if bt(a) == (g, m) and T[a][0] >> i & 1]
            for g in [0, 1]
            for m in K
            for i in I
        }
        W = [k for k in BG if BG[k]]
        R = [(4, m, i) for m in H for i in I if mask(m) >> i & 1] + [
            (5, 0, i) for i in I
        ]

        def side(x):
            g, m, i = x
            return (g ^ 2, m, i) if g < 4 else x

        def tr(x, p, r):
            g, m, i = x
            return (g, apply(m, r) + (m & 16), p[i])

        def local(x, u):
            g, m, i = x
            if g < 4:
                if g >= 2:
                    u = flip(u)
                return gather(B[a](i, u) for a in BG[(g % 2, m, i)])
            return (Dz[m] if g == 4 else Dw)(i, u)

        cross = {}

        def prod(x, y):
            g, m, i = x
            h, o, j = y
            if g // 2 == h // 2:
                return local(x, j) if (g, m) == (h, o) else []
            if m & o & 15:
                return []
            if m & o & 16 and (m | o) & 15 == 15:
                return []
            if (
                g % 2 == h % 2 == 0
                and g < 4
                and h < 4
                and i == j
                and ((m | o) | membership(i)) & 15 == 15
            ):
                return []
            if (x, y) not in cross:
                ux = len(idx)
                idx[("P", x, y)] = ux
                for p, r, _, _ in perms:
                    a, b = tr(x, p, r), tr(y, p, r)
                    cross[a, b] = cross[b, a] = cross[side(a), side(b)] = cross[
                        side(b), side(a)
                    ] = ux
            return [(cross[x, y], 1)]

        V = [W, [side(x) for x in W], R]
        U = sum(V, [])
        for x in W + R:
            for i in I:
                target = local(x, i)
                for s in V:
                    add(
                        lin(
                            (1, gather(prod(x, y) for y in s if y[2] == i)),
                            (-1, target),
                        )
                    )
                for l, t in enumerate(labels):
                    if t >> i & 1:
                        add(
                            lin(
                                (
                                    1,
                                    gather(
                                        prod(x, y)
                                        for y in U
                                        if y[2] == i and y[1] >> l & 1
                                    ),
                                ),
                                (-1, target),
                            )
                        )
            for g in [0, 2]:
                if x[0] // 2 == g // 2:
                    continue
                for m in H:
                    add(
                        lin(
                            (
                                1,
                                gather(
                                    prod(x, y)
                                    for y in V[g // 2]
                                    if y[0] == g and y[1] & 15 == m
                                ),
                            ),
                            (-1, local(x, 4 + m + 8 * g)),
                        )
                    )
            for g in [1, 3, 4]:
                if x[0] // 2 == g // 2:
                    continue
                for m in H:
                    add(gather(prod(x, y) for y in V[g // 2] if y[:2] == (g, m)))
        if mode == "S":
            for m in K:
                for o in K:
                    a0 = [a for a in range(n) if bt(a) == (0, m)]
                    b0 = [b for b in range(n) if bt(b) == (0, o)]
                    add(
                        lin(
                            (
                                1,
                                gather(
                                    prod(x, y)
                                    for x in W
                                    if x[:2] == (0, m)
                                    for y in V[1]
                                    if y[:2] == (2, o)
                                ),
                            ),
                            (-1, gather(X(a, b) for a in a0 for b in b0)),
                        )
                    )

        def Cplus(x, y):
            if x[0] < 4 and y[0] < 4:
                return lin((2, prod(x, y)), (2, prod(x, side(y))))
            return lin((1 if x[0] >= 4 and y[0] >= 4 else 2, prod(x, y)))

        psd(W + R, Cplus)
        psd(W, lambda x, y: lin((1, prod(x, y)), (-1, prod(x, side(y)))))

    def simplify(row):
        co = {}
        for i, k in row:
            co[i] = co.get(i, 0) + k
        return [(i, k) for i, k in sorted(co.items()) if k != 0]

    neweq = []
    seen = set()
    for row, rhs in eq:
        r = simplify(row)
        t = (tuple(r), rhs)
        if r and t not in seen:
            seen.add(t)
            neweq.append((r, rhs))
    eq = neweq
    blocks = [(sz, {ij: simplify(row) for ij, row in g.items()}) for sz, g in blocks]
    return n, len(idx), eq, blocks


def check(labels, certificate):
    """Test that the right side plus the absolute coefficient sum is negative."""
    n, nvars, eq, blocks = system(labels)
    linear, factors = certificate
    if len(eq) != len(linear) or len(blocks) != len(factors):
        raise ValueError("wrong certificate size")
    if not all(type(v) is int for v in linear):
        raise ValueError("noninteger coefficients")

    rhs = 0
    residual = [0] * nvars
    for (row, b), v in zip(eq, linear):
        rhs += v * b
        for j, c in row:
            residual[j] += v * c
    for (size, block), F in zip(blocks, factors):
        if len(F) != size or any(len(r) != size for r in F):
            raise ValueError("wrong matrix size")
        if any(type(v) is not int for r in F for v in r):
            raise ValueError("noninteger matrix")
        for (i, j), terms in block.items():
            w = sum(a * b for a, b in zip(F[i], F[j]))
            if i != j:
                w *= 2
            for k, c in terms:
                residual[k] -= w * c

    err = sum(abs(r) for r in residual)
    if rhs + err >= 0:
        raise ValueError((labels, rhs, err))
    return n, rhs, err


def planned():
    basicset = set(
        """1111 1112 1113 1116 1117 111e 111f 1122 1123 1124 1125 1126 1127 112c 112d 112e 112f 1133 1135 1136 1137 113c 113d 113e 113f 1166 1167 116a 116b 116e 116f 1177 117b 117e 117f 11ee 11ef 11ff 1233 1234 1235 1237 123c 123d 123f 1247 1248 1249 124b 124f 1255 1256 1257 1259 125a 125b 125c 125d 125e 125f 1277 127b 127c 127d 127f 12cc 12cd 12cf 12dd 12de 12df 12ff 1333 1335 1336 1337 133c 133d 133e 133f 1356 1357 1359 135a 135b 135e 135f 1366 1367 136a 136b 136c 136d 136e 136f 1377 137b 137c 137e 137f 13cc 13cd 13ce 13cf 13dd 13de 13ee 13ef 13ff 1666 1667 166a 166b 166e 166f 1677 167a 167b 167e 167f 16ac 16ad 16ae 16af 16bb 16bd 16be 16bf 16ee 16ef 16ff 1777 177b 177e 177f 17be 17ee 17ef 17ff 1eee 1eef 1eff 1fff 3333 3335 3337 333c 333d 333f 3355 3356 3357 335a 335b 335c 335d 335e 3377 337b 337c 337d 337f 33cc 33cd 33cf 33dd 33de 3567 3569 356b 356f 3577 357a 357b 357e 359e 35ac 35ad 35af 35bb 35be 35ee 35ef 3777 377b 377c 37bc 37cd 37cf 37de 3cff 3ddd 3dde 3def 7777""".split()
    )
    quads = set("335f 777f".split())
    for labels in cases():
        name = code(labels)
        if name.count("f") >= 3:
            continue  # handled analytically
        if name in basicset:
            yield labels, "R", ALL
        elif name in quads:
            yield labels, "Q", ALL
        elif name in ("37df", "37ff", "77bf"):
            yield labels, "C", ALL
        elif name == "77bd":
            yield labels, "C", ALL
        elif name == "7bff":
            yield labels, "S", ALL
        elif name == "7bdf":
            yield labels, "C", (7, 11, 13, 15)
        else:
            yield labels, "J", ALL


def verify():
    if len(list(cases())) != 230:
        raise ValueError("unexpected number of labels")
    count = Counter()
    folder = Path(__file__).parent
    for v in planned():
        name = case_name(v)
        with gzip.open(folder / (name + ".json.gz"), "rt") as stream:
            print(name, *check(v, json.load(stream)), flush=True)
        count[v[1]] += 1
    print(count)


if __name__ == "__main__":
    verify()
