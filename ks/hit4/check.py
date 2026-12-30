"""Verify the 65 certificates for hitting three bases at a root of support at most four."""

import gzip
import json
from functools import lru_cache
from pathlib import Path
from itertools import permutations, combinations_with_replacement


def cases():
    ps = [
        [sum((a >> j & 1) << e[j] for j in range(4)) for a in range(16)]
        for e in permutations(range(4))
    ]
    for v in combinations_with_replacement(range(1, 16), 3):
        if any(tuple(sorted(p[a] for a in v)) < v for p in ps):
            continue
        yield v


def case_name(v):
    return "".join("%x" % a for a in v)


def event_types(labels):
    for s in range(1, 16):
        for m in range(1 << len(labels)):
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


def system(labels, slot_equations=None):
    """Return equations and positive semidefinite matrix expressions for these labels."""
    I = range(4)
    L = range(3)
    H = range(8)

    def mask(m):
        return sum(
            1 << i
            for i in I
            if all(not m >> l & 1 or t >> i & 1 for l, t in enumerate(labels))
        )

    def membership(i):
        return sum(1 << l for l, t in enumerate(labels) if not t >> i & 1)

    base = list(event_types(labels))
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
            if all(apply(t, p) == labels[r[l]] for l, t in enumerate(labels)):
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
                    + [12 + apply(h, r) for h in H]
                )
                perms.append((p, r, trans, probe))

    def flip(i):
        return i if i < 4 else i + 8 if i < 12 else i - 8

    # Identify scalar variables under these permutations and B-C exchange.
    # X is the symmetric matrix between positive B and C class sums.
    @lru_cache(maxsize=None)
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

        return idx.setdefault((e, min(terms())), len(idx))

    eq = []
    blocks = []

    slots = []

    def add(row, rhs=0, slot=None):
        if row:
            eq.append((row, rhs))
            slots.append(slot)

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
            12 + h
            for h in H
            if any(t[1] == h and not zero[a][b] for b, t in enumerate(base))
        ]

        # Probes are q_i (0..3), beta_m (4..11), gamma_m (12..19).
        # For a positive type its own beta projects onto the sum of the q projections.
        def coeff(i):
            if 4 <= i < 12:
                return [j for j in I if j in allowed] if a < n and i == m + 4 else []
            return [i] if i in allowed else []

        def row(i, j):
            return [(v("B", a, x, y), 1) for x in coeff(i) for y in coeff(j)]

        psd(allowed, row)
        for i in allowed:
            total = gather(row(i, j) for j in I)
            if a >= n:
                add(total)
            add(lin((1, total), (-1, gather(row(i, 12 + h) for h in H))))
            for l, t in enumerate(labels):
                add(
                    lin(
                        (1, gather(row(i, j) for j in I if t >> j & 1)),
                        (-1, gather(row(i, 12 + h) for h in H if h >> l & 1)),
                        (-int(m >> l & 1), total),
                    )
                )
        # Inner product of the class sum with gamma_h, expressed via X.
        if a < n:
            for h in H:
                add(
                    lin(
                        (1, row(4 + m, 12 + h)),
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

    P = range(20)

    def support(h):
        return [i + 4 for i in range(16) if not (i % 8) & h]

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
    # All four covers and three specified bases give the same total matrix.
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
                add(lin((-1, R), (1, rv), (1, gather(t(i, j) for t in Lh))), slot=(l, i, j))

    def simplify(row):
        co = {}
        for i, k in row:
            co[i] = co.get(i, 0) + k
        return [(i, k) for i, k in sorted(co.items()) if k != 0]

    neweq = []
    seen = set()
    for (row, rhs), slot in zip(eq, slots):
        r = simplify(row)
        t = (tuple(r), rhs)
        if r and t not in seen:
            seen.add(t)
            neweq.append((r, rhs))
            if slot_equations is not None:
                slot_equations.append(slot)
    eq = neweq
    blocks = [(sz, {ij: simplify(row) for ij, row in g.items()}) for sz, g in blocks]
    return n, len(idx), eq, blocks


def check(labels, certificate, slot_equations=None):
    """Test that the right side plus the absolute coefficient sum is negative."""
    n, nvars, eq, blocks = system(labels, slot_equations)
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


if __name__ == "__main__":
    if len(list(cases())) != 65:
        raise ValueError("unexpected number of labels")
    folder = Path(__file__).parent
    for labels in cases():
        name = case_name(labels)
        with gzip.open(folder / (name + ".json.gz"), "rt") as f:
            print(name, *check(labels, json.load(f)), flush=True)
