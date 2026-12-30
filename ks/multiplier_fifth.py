"""Verify the all-sixth-powers exclusions at p = 1801 and p = 1933.

The numerical seed only proposes integers. The affine identity and the
positive semidefinite test are checked with bounded integer arithmetic.
Run with ordinary Python 3 and NumPy. Keep assertions enabled.
"""

from fractions import Fraction
from pathlib import Path
from math import isqrt, lcm
import sys
import numpy as np
import lzma

P, HSIZE = 1801, 300


def group():
    """Order H by a generator. Check the graph and its parameters."""
    p, h = P, HSIZE
    assert all(p % k for k in range(2, isqrt(p) + 1))
    subgroup = {pow(k, 6, p) for k in range(1, p)}
    assert len(subgroup) == h and p - 1 in subgroup
    g = next(k for k in range(2, p) if len({pow(k, i, p) for i in range(p - 1)}) == p - 1)
    H = [pow(g, 6 * i, p) for i in range(h)]
    assert set(H) == subgroup
    T = [k for k in H if (1 - k) % p in subgroup]
    assert all((u - v) % p not in subgroup for u in T for v in T)
    return H


def four(H):
    """Build the shorter words, equations E x = b and map A = 2 S."""
    p, h = P, HSIZE
    hs = set(H)
    log = {v: i for i, v in enumerate(H)}
    inv = {v: pow(v, -1, p) for v in H}

    def canonical(word):
        keys = []
        for v in (word, word[::-1]):
            for i in range(len(v)):
                u = v[i:] + v[:i]
                a = inv[(u[1] - u[0]) % p]
                keys.append(tuple((k - u[0]) * a % p for k in u[2:]))
        return min(keys)

    names = {}

    def index(*word):
        k = canonical(word)
        return names.setdefault(k, len(names))

    unused = set(range(1, p))
    common, blocks = {}, {}
    while unused:
        r = min(unused)
        unused -= {r * u % p for u in H}
        N = common[r] = sorted(k for k in H if (k - r) % p in hs)
        blocks[r] = [[index(0, b, r, d) for d in N] for b in N]
    K = [index(0, 1, 0, t) for t in H]
    n = len(names)
    T = common[1]
    # The linear form tri[c] x equals twice the triangle moment.
    canonical_tri = {}
    for c in reversed(T):
        row = [index(0, 1, c, t) for t in H if (t - c) % p in hs]
        canonical_tri[canonical((0, 1, c))] = np.bincount(row, minlength=n)
    tri = {c: canonical_tri[canonical((0, 1, c))] for c in T}
    E = [np.bincount(K, minlength=n), sum(tri.values())]
    rhs = [3, 4]
    for r, rows in blocks.items():
        for b, row in zip(common[r], rows):
            values = np.bincount(row, minlength=n)
            if r == 1:
                values -= tri[b]
            E.append(values)
            rhs.append(0)
    # A in coordinate format, with row labels (log(t), log(w)).
    four_pos, four_word, A = [], [], []
    for i, t in enumerate(H):
        for j, w in enumerate(H):
            c = (1 - w) % p
            row = i * h + j
            if (t - c) % p in hs:
                v = (t - c) * inv[t] % p
                q = index(0, 1, c, t)
                four_pos.append(row * h + log[v])
                four_word.append(q)
                A.append((row, q, 4))
            elif c == t:
                A.extend((row, k, 3 * tri[c][k]) for k in np.flatnonzero(tri[c]))
    assert len(names) == n
    assert set(four_word) == set(range(n))
    return (
        np.array(four_pos),
        np.array(four_word),
        np.array(A).T.copy(),
        np.array(E),
        np.array(rhs),
    )


def five(H):
    """Classify genuine five-cycles by affine and dihedral symmetry."""
    h, p = HSIZE, P
    log = np.full(p, -1, dtype=np.int64)
    log[H] = np.arange(h)
    c = 1 - np.array(H)
    positions, keys = [], []
    for i, t in enumerate(H):
        # Edges are 1, -w, t(1-v)-(1-w), tv, -t, in this order.
        s = log[(t * c[None, :] - c[:, None]) % p]
        j, k = np.nonzero(s >= 0)
        code = (i * h + j) * h + k
        positions.append(code.astype(np.int32))
        edges = [0, (j + h // 2) % h, s[j, k], (i + k) % h, (i + h // 2) % h]
        for first in range(5):
            for direction in (1, -1):

                def edge(a):
                    return edges[(first + direction * a) % 5]

                ti = (edge(-1) - edge(0) + h // 2) % h
                wi = (edge(1) - edge(0) + h // 2) % h
                vi = (edge(-2) - edge(-1) + h // 2) % h
                code = np.minimum(code, (ti * h + wi) * h + vi)
        keys.append(code.astype(np.int32))
    ids = np.unique(np.concatenate(keys), return_inverse=True)[1]
    return np.concatenate(positions), ids.astype(np.int32)


def suggest(ip, ix, jp, jx, x, y):
    """A floating-point heuristic. No correctness assumption is made."""
    h = HSIZE
    B = np.zeros((h, h, h))
    B.ravel()[ip] = x[ix]
    B.ravel()[jp] = y[jx]
    F = np.fft.rfft(B, axis=0)
    del B
    for A in F:
        w, v = np.linalg.eigh(A)
        q = w < 0
        A[:] = -(v[:, q] * w[q]) @ v[:, q].conj().T
    return np.fft.irfft(F, axis=0)


def force_sums(M, pos, ix, target):
    """Set each orbit sum exactly, preserving the transpose relation."""
    h = HSIZE
    vals = M.ravel()
    deficit = target.copy()
    np.subtract.at(deficit, ix, vals[pos])
    counts = np.bincount(ix)
    assert counts.min() >= 1 and counts.max() <= 10
    vals[pos] += np.floor_divide(deficit + counts // 2, counts)[ix]
    remainder = target.copy()
    np.subtract.at(remainder, ix, vals[pos])
    rev = ((-(pos // (h * h))) % h) * h * h + (pos % h) * h + pos // h % h
    fixed = pos == rev
    reps = np.empty(len(counts), dtype=np.int32)
    reps[ix] = pos
    reps[ix[fixed]] = pos[fixed]
    twin = ((-(reps // (h * h))) % h) * h * h + (reps % h) * h + reps // h % h
    fixed = reps == twin
    assert np.all(remainder[~fixed] % 2 == 0)
    vals[reps[fixed]] += remainder[fixed]
    vals[reps[~fixed]] += remainder[~fixed] // 2
    vals[twin[~fixed]] += remainder[~fixed] // 2


def check_sums(M, pos, ix, target):
    assert np.max(np.bincount(ix)) <= 10
    actual = np.zeros_like(target)
    np.add.at(actual, ix, M.ravel()[pos])
    assert np.array_equal(actual, target)


def integral_dual(V, data, z, lam, subdivisions=1):
    """Adjust a numerical proposal to a strict affine separator."""
    ip, ix, jp, jx, A, E, rhs = data
    h = HSIZE
    assert V.shape == (h, h, h)
    for X in (V, z, lam):
        assert np.isfinite(X).all() and np.max(np.abs(X)) < 2**40
    M = np.rint(V).astype(np.int64, order="C")
    z = 4 * np.rint(z / 4).astype(np.int64)
    lam = 2 * np.rint(lam / 2).astype(np.int64)
    assert np.max(np.abs(z)) < 2**41 and np.max(np.abs(lam)) < 2**41
    assert E.shape[0] * np.max(np.abs(E)) < 2**18
    assert np.max(np.abs(A[2])) < 512 and np.max(np.bincount(A[1])) < 512
    # E^T lam - S^T z, and C^T z, with A = 2 S.
    tx = E.T @ lam
    np.subtract.at(tx, A[1], (z[A[0]] // 2) * A[2])
    ty = np.zeros(1 + int(jx.max()), dtype=np.int64)
    assert np.max(np.bincount(jx)) <= 10
    np.add.at(ty, jx, z[subdivisions * (jp // h) + jp % subdivisions])
    for i in range(h):
        if i < (-i) % h:
            M[-i] = M[i].T
        elif i == (-i) % h:
            M[i] = np.tril(M[i]) + np.tril(M[i], -1).T
    force_sums(M, ip, ix, tx)
    force_sums(M, jp, jx, ty)
    assert np.max(np.abs(M)) < 2**54
    assert all(np.array_equal(M[i], M[-i].T) for i in range(h))
    check_sums(M, ip, ix, tx)
    check_sums(M, jp, jx, ty)
    beta = int(rhs @ lam)
    assert beta < 0
    shift = (-beta - 1) // 3
    assert beta + 3 * shift < 0
    M[0] += shift * np.eye(h, dtype=np.int64)
    return M, beta, shift


def cos_table(h, scale):
    """Integer approximations with componentwise absolute error below one."""
    assert h % 4 == 0 and scale <= 2**36
    pi = Fraction(314159265358979323846, 10**20)

    def arctan(q):
        return sum(Fraction((-1) ** i, (2 * i + 1) * q ** (2 * i + 1)) for i in range(20))

    # Machin's identity plus the alternating-series bound.
    assert abs(pi - 16 * arctan(5) + 4 * arctan(239)) + Fraction(20, 5**41) < Fraction(1, 10**19)
    first = []
    for k in range(h // 4 + 1):
        a = 2 * pi * k / h
        term = val = Fraction(1)
        for i in range(1, 16):
            term *= -a * a / ((2 * i) * (2 * i - 1))
            val += term
        assert scale * (abs(term) + Fraction(1, 10**19)) < Fraction(1, 2)
        first.append(round(scale * val))
    first.extend(-v for v in first[-2::-1])
    first.extend(first[-2:0:-1])
    assert len(first) == h and max(map(abs, first)) <= scale
    return np.array(first, dtype=np.int64)


def verify_psd(M, shift):
    """Certify the block circulant by integer factors and row sums."""
    h = HSIZE
    assert np.max(np.abs(M)) < 2**52 and h < 1024
    mass = np.sum(np.abs(M), axis=0)
    bound = int(mass.max())
    assert bound > 0
    scale = 2 ** min(36, 57 - bound.bit_length())
    assert bound * scale < 2**57
    assert bound < 2**40
    err = 2 * int(np.max(mass.sum(axis=1)))
    period = lcm(h, 4)
    cos = cos_table(period, scale)
    flat = np.ascontiguousarray(M.reshape(h, -1).T)
    delta = max(4 * err, (scale * shift) // 40)
    assert delta < 2**57
    minimum = 2**61
    for j in range(h // 2 + 1):
        phase = ((period // h) * j * np.arange(h)) % period
        F = (flat @ cos[phase]).reshape(h, h)
        G = (flat @ cos[(period // 4 - phase) % period]).reshape(h, h)
        assert np.array_equal(F, F.T) and np.array_equal(G, -G.T)
        # Any integer L is permissible. Cholesky proposes one.
        L = np.linalg.cholesky(F + 1j * G - delta * np.eye(h))
        assert np.isfinite(L).all() and np.max(np.abs(L)) < 2**30
        U = np.rint(L.real).astype(np.int64)
        V = np.rint(L.imag).astype(np.int64)
        # Each squared row norm is below 2^59. This bounds every
        # partial dot product in the integer products below.
        rows = ((np.abs(U) // 1024 + 1) ** 2 + (np.abs(V) // 1024 + 1) ** 2).sum(axis=1)
        assert np.max(rows) < 2**39
        A = F - U @ U.T - V @ V.T
        B = G - V @ U.T + U @ V.T
        assert max(np.max(np.abs(A)), np.max(np.abs(B))) < 2**52
        gap = 2 * A.diagonal() - (np.abs(A) + np.abs(B)).sum(axis=1)
        assert np.min(gap) > err
        minimum = min(minimum, int(np.min(gap)) - err)
    return scale, minimum


def matrices():
    H = group()
    ip, ix, A, E, rhs = four(H)
    jp, jx = five(H)
    return ip, ix, jp, jx, A, E, rhs


def refine(V, data, z, lam, subdivisions=1):
    """Optional numerical warm-up. All exact checks come afterwards."""
    ip, ix, jp, jx, A, E, rhs = data
    tx = E.T @ lam
    np.subtract.at(tx, A[1], 0.5 * z[A[0]] * A[2])
    ty = np.bincount(jx, z[subdivisions * (jp // HSIZE) + jp % subdivisions])
    flat = np.ascontiguousarray(V).ravel().copy()
    for pos, orbit, target in ((ip, ix, tx), (jp, jx, ty)):
        diff = (target - np.bincount(orbit, flat[pos])) / np.bincount(orbit)
        flat[pos] += diff[orbit]
    correction = flat.reshape(V.shape) - V
    F = np.fft.rfft(V + 2 * correction, axis=0)
    for G in F:
        w, v = np.linalg.eigh(G)
        mask = w < 0
        G -= (v[:, mask] * w[mask]) @ v[:, mask].conj().T
    return np.fft.irfft(F, axis=0) - correction


def main(prime=1801):
    global P, HSIZE
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert prime in (1801, 1933)
    P, HSIZE = prime, (prime - 1) // 6
    data = matrices()
    seed_name = "fifth.txt.xz" if prime == 1801 else f"fifth_{prime}.txt.xz"
    path = Path(__file__).with_name("index6") / seed_name
    verify_seed(data, path)


def verify_seed(data, path, subdivisions=1):
    ip, ix, jp, jx, A, E, rhs = data
    assert HSIZE % subdivisions == 0
    assert all(a.dtype == np.int64 for a in (A, E, rhs))
    seed = np.fromstring(lzma.open(path, "rt").read(), sep=" ", dtype=np.int64)
    nx, ny = int(ix.max()) + 1, int(jx.max()) + 1
    assert len(seed) == 2 + nx + ny + subdivisions * HSIZE**2 + len(E)
    x, y, z, lam = np.split(
        seed[2:].astype(float), [nx, nx + ny, nx + ny + subdivisions * HSIZE**2]
    )
    V = suggest(ip, ix, jp, jx, x, y) * float(seed[0])
    for _ in range(int(seed[1])):
        V = refine(V, data, z, lam, subdivisions)
    M, beta, shift = integral_dual(V, data, z, lam, subdivisions)
    del V
    precision, gap = verify_psd(M, shift)
    print(f"p={P} x={nx} y={ny} beta={beta} shift={shift} precision={precision} gap={gap}")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 1801)
