"""Integer check for doubly used rays at six further bases."""

from itertools import permutations, combinations
from pathlib import Path
from collections import Counter
import json, lzma

LABELS = (7, 11, 13, 15)
UNRESTRICTED = tuple(range(15))
TRIPLES = {11, 13, 14}


def code(u):
    return "".join("%x" % i for i in u)


def cases(split):
    # Masks 14 and 13 are present on the unrestricted side. Mask 11
    # occurs on the restricted side if split, and only on the other otherwise.
    V = set(UNRESTRICTED) - {0} - (set() if split else TRIPLES)
    fixed = {11} if split else set()
    special = {1, 2} if split else {1, 2, 4}
    syms = []
    for p in permutations(range(3)):
        tr = tuple(
            sum(1 << j for i, j in enumerate(p + (3,)) if m >> i & 1)
            for m in UNRESTRICTED
        )
        if not split or tr[11] == 11:
            syms.append(tr)
    for k in (6, 5):
        for ans in combinations(sorted(V), k):
            A = set(ans)
            if not fixed.issubset(A):
                continue
            if (k == 6) != special.issubset(A):
                continue
            if k == 5 and len(special - A) == 1:
                continue  # pad to six by adding the one missing singleton
            if any(tuple(sorted(p[m] for m in ans)) < ans for p in syms):
                continue
            yield (0,) + ans


def parameters(masks, joint):
    return LABELS, masks, UNRESTRICTED, joint


def types(labels, a, b):
    # For index i, only the complementary membership in K_i can trigger a
    # forbidden contact. Enlarge the support where that opposite mask is absent.
    for m in sorted(set((0,) + a)):
        allowed = 0
        relevant = 0
        for i in range(4):
            requires = sum(1 << l for l, t in enumerate(labels) if t >> i & 1)
            if (m & requires) == m:
                allowed |= 1 << i
                if (requires ^ m) in (0,) + b:
                    relevant |= 1 << i
        for s in range(1, 16):
            if s & allowed == s and s | relevant == allowed:
                yield s, m


def forbidden(t, u, labels):
    s, m = t
    r, h = u
    if m & h:
        return True
    z = s & r
    for l, a in enumerate(labels):
        if not ((m | h) >> l & 1):
            z &= ~a
    return bool(z)


def system(v):
    """Create the Gram matrix constraints for a single mask test."""
    labels, a, b, joint = v
    Q = 4
    M = 16
    B = list(types(labels, a, b))
    C = list(types(labels, b, a))
    T = B + C
    A = range(Q)
    n = len(B)
    k = len(T)
    L = range(n)
    R = range(n, k)
    idx = {}

    def var(*key):
        return idx.setdefault(key, len(idx))

    p = [var("p", i) for i in range(k)]
    z = [var("z", j) for j in A]

    def x(i, j):
        if i > j:
            i, j = j, i
        if forbidden(T[i], T[j], labels):
            return []
        return [(var("X", i, j), 1)]

    def y(i, j, sign=1):
        if T[i][0] >> j & 1:
            return [(var("Y", i, j), sign)]
        return []

    def cat(rows):
        return [u for r in rows for u in r]

    eq = [([(x, 1) for x in z], 1)]
    for U, V in [(L, R), (R, L)]:
        eq.append(([(x, 1) for i, x in enumerate(p) if i in U], 1))
        for i in U:
            eq.append((cat(x(i, j) for j in V) + [(p[i], -1)], 0))
            eq.append((cat(y(i, j) for j in A) + [(p[i], -1)], 0))
            for l, t in enumerate(labels):
                terms = [(p[i], 1)] if T[i][1] >> l & 1 else []
                terms += cat(x(i, j) for j in V if T[j][1] >> l & 1)
                terms += cat(y(i, j, -1) for j in A if t >> j & 1)
                if terms:
                    eq.append((terms, 0))
        for j in A:
            eq.append((cat(y(i, j) for i in U) + [(z[j], -1)], 0))
    for l, t in enumerate(labels):
        for j in A:
            terms = cat(y(i, j) for i in range(k) if T[i][1] >> l & 1)
            if t >> j & 1:
                terms.append((z[j], -1))
            if terms:
                eq.append((terms, 0))
    G = {}
    for i in range(k):
        G[i, i] = [(p[i], 1)]
        for j in A:
            G[k + j, i] = y(i, j)
    for j in A:
        G[k + j, k + j] = [(z[j], 1)]
    for i in R:
        for j in L:
            G[i, j] = x(i, j)
    blocks = [(k + Q, G)]
    if not joint:
        return k, len(idx), eq, blocks

    # For the larger test add the Gram matrices of the projected probes.
    def dot(*terms):
        return [(i, c * d) for c, r in terms for i, d in r]

    def mask(m):
        s = (1 << Q) - 1
        for l, u in enumerate(labels):
            if m >> l & 1:
                s &= u
        return s

    def add(row):
        if row:
            eq.append((row, 0))

    def psd(S, row):
        if S:
            blocks.append(
                (
                    len(S),
                    {
                        (i, j): row(r, s)
                        for i, r in enumerate(S)
                        for j, s in enumerate(S)
                        if i >= j
                    },
                )
            )

    # Probe indices 0..3 are the q vectors, then the B and C membership sums.
    bm = sorted(set((0,) + a))
    cm = sorted(set((0,) + b))
    D = {Q + j: (0, m) for j, m in enumerate(bm)}
    D.update({Q + len(bm) + j: (1, m) for j, m in enumerate(cm)})
    P = range(Q + len(D))
    I = list(A)

    def grp(d):
        side, m = D[d]
        return [t for t in (L if side == 0 else R) if T[t][1] == m]

    def g(i, j):
        """Unprojected probe Gram entries in terms of the first matrix."""
        if i < j:
            return g(j, i)
        if i < Q:
            return [(z[i], 1)] if i == j else []
        if j < Q:
            return cat(y(t, j) for t in grp(i))
        if i == j:
            return [(p[t], 1) for t in grp(i)]
        if D[i][0] == D[j][0]:
            return []
        return cat(x(t, u) for t in grp(i) for u in grp(j))

    def final(tag, h, S, zero):
        def row(i, j):
            return [(var(tag, h, min(i, j), max(i, j)), 1)] if i in S and j in S else []

        psd(S, row)
        if zero:
            for i in S:
                add(cat(row(i, j) for j in I))
        return row

    def available(h):
        return [d for d in D if not D[d][1] & h]

    def Am(i):
        return (M - 1) ^ sum(1 << l for l, w in enumerate(labels) if w >> i & 1)

    Ar = [final("Ar", j, [j] + available(Am(j)), False) for j in I]
    Az = [final("Az", h, available(h), True) for h in range(M)]
    Dz = [
        final("Dz", h, [i for i in I if mask(h) >> i & 1] + available(h), True)
        for h in range(M)
    ]
    Dw = final("Dw", 0, P, False)

    def project(t, side, h):
        """One projected probe Gram matrix in cover B (0) or C (1)."""
        active = t < k
        s = T[t][0] if active else mask(h)
        S = [i for i in I if s >> i & 1]
        U = S + [
            d
            for d in available(h)
            if D[d][0] != side
            and (not active or any(not forbidden(T[t], T[u], labels) for u in grp(d)))
        ]

        def indices(i):
            if i in U:
                return [i]
            if active and i >= Q and D[i] == (side, h):
                return S
            return []

        def row(i, j):
            return [
                (var("pr", t, min(r, c), max(r, c)), 1)
                for r in indices(i)
                for c in indices(j)
            ]

        psd(U, row)
        for i in U:
            total = cat(row(i, j) for j in I)
            target = []
            if active:
                if i < Q:
                    target = y(t, i)
                else:
                    target = cat(x(t, u) for u in grp(i))
            add(dot((1, total), (-1, target)))
            add(dot((1, total), (-1, cat(row(i, j) for j in D if D[j][0] != side))))
            for l, w in enumerate(labels):
                add(
                    dot(
                        (1, cat(row(i, j) for j in I if w >> j & 1)),
                        (-1, cat(row(i, d) for d in D if D[d][1] >> l & 1)),
                    )
                )
        return row

    Pg = [project(t, int(t >= n), m) for t, (s, m) in enumerate(T)]
    Bz = [project(k + h, 0, h) for h in range(M)]
    Cz = [project(k + M + h, 1, h) for h in range(M)]

    def basis(U):
        for i in P:
            for j in range(i + 1):
                add(dot((1, cat(t(i, j) for t in U)), (-1, g(i, j))))

    basis(Ar + Az)
    basis(Dz + [Dw])
    basis(Pg[:n] + Bz)
    basis(Pg[n:] + Cz)
    for l, w in enumerate(labels):
        basis(
            [Ar[i] for i in I if Am(i) >> l & 1]
            + [Pg[t] for t, (s, m) in enumerate(T) if m >> l & 1]
            + [t for u in (Az, Dz, Bz, Cz) for h, t in enumerate(u) if h >> l & 1]
        )

    for i in A:
        k0 = sum(t >> i & 1 for t in labels)
        for h in range(k0 + 1):
            t0 = [
                a
                for a, (s, m) in enumerate(T)
                if s >> i & 1 and m.bit_count() >= (h if a < n else k0 - h)
            ]

            def extra(j, l):
                return dot((1, g(j, l)), (-1, cat(Pg[a](j, l) for a in t0)))

            psd(P, extra)

    if joint:
        # Project q_i onto the positive and zero parts of every membership in B,C,D.
        # Tags B+,B0,C+,C0,D0,Dx.
        V = {(2 * side, m): [Pg[t] for t in grp(d)] for d, (side, m) in D.items()}
        for s, U in ((1, Bz), (3, Cz), (4, Dz)):
            for m, op in enumerate(U):
                V[s, m] = [op]
        V[5, 0] = [Dw]
        U = [(s, m, i) for s, m in V for i in I if mask(m) >> i & 1]

        def local(a, j):
            s, m, i = a
            return cat(v(i, j) for v in V[s, m])

        def prod(x, y):
            s, m, i = x
            t, h, j = y
            if s // 2 == t // 2:
                return local(x, j) if (s, m) == (t, h) else []
            if m & h:
                return []
            if {s, t} == {0, 2} and i == j and (m | h | Am(i)) == M - 1:
                return []
            return [(var("Z", min(x, y), max(x, y)), 1)]

        for x in U:
            for i in I:
                for side in range(3):
                    add(
                        dot(
                            (
                                1,
                                cat(
                                    prod(x, y)
                                    for y in U
                                    if y[0] // 2 == side and y[2] == i
                                ),
                            ),
                            (-1, local(x, i)),
                        )
                    )
                for l, t in enumerate(labels):
                    if t >> i & 1:
                        add(
                            dot(
                                (
                                    1,
                                    cat(
                                        prod(x, y)
                                        for y in U
                                        if y[2] == i and y[1] >> l & 1
                                    ),
                                ),
                                (-1, local(x, i)),
                            )
                        )
            for d, (side, m) in D.items():
                add(
                    dot(
                        (1, cat(prod(x, y) for y in U if y[:2] == (2 * side, m))),
                        (-1, local(x, d)),
                    )
                )
            for s, m in V:
                if s in (1, 3, 4):
                    add(cat(prod(x, y) for y in U if y[:2] == (s, m)))
        psd(U, prod)
    return k, len(idx), eq, blocks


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


def verify():
    counts = Counter()
    for split, target in enumerate((74, 279)):
        tests = list(cases(split))
        if len(tests) != target:
            raise ValueError("unexpected number of mask families")
        with lzma.open(Path(__file__).with_name("split%d.xz" % split), "rt") as source:
            for a in tests:
                joint, cert = json.loads(next(source))
                if type(joint) is not bool:
                    raise ValueError("invalid test mode")
                counts[split, joint] += 1
                print(
                    split,
                    code(a),
                    "J" if joint else "R",
                    *check(parameters(a, joint), cert),
                    flush=True
                )
            if source.read().strip():
                raise ValueError("unexpected extra certificates")
    print(dict(counts))


if __name__ == "__main__":
    verify()
