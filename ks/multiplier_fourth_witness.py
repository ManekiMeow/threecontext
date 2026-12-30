"""Exact feasible averaged fourth-order moments on sixth-power graphs."""

from pathlib import Path
import numpy as np
import lzma
from math import isqrt, lcm
import multiplier_fifth as mf


def dominates(F, G, err, delta=2**43):
    # Prove F+iG is positive definite with all eigenvalues above err.
    h = len(F)
    assert h <= 600
    assert np.array_equal(F, F.T) and np.array_equal(G, -G.T)
    L = np.linalg.cholesky(F + 1j * G - (err + delta) * np.eye(h))
    assert np.isfinite(L).all() and np.max(np.abs(L)) < 2**30
    U = np.rint(L.real).astype(np.int64)
    V = np.rint(L.imag).astype(np.int64)
    rows = ((np.abs(U) // 1024 + 1) ** 2 + (np.abs(V) // 1024 + 1) ** 2).sum(axis=1)
    assert np.max(rows) < 2**39
    A = F - U @ U.T - V @ V.T
    B = G - V @ U.T + U @ V.T
    assert max(np.max(np.abs(A)), np.max(np.abs(B))) < 2**51
    gap = 2 * A.diagonal() - (np.abs(A) + np.abs(B)).sum(axis=1)
    assert np.min(gap) > err


def global_gram(H, p, X, denominator):
    """X[v,u] is [1,0,v,v+u] times denominator. Last row means v=0."""
    h = len(H)
    idx = np.arange(h)
    u = np.array(H)
    v = np.r_[u, 0]
    # Check Hermitian symmetry and the null relation coefficientwise.
    assert np.array_equal(X[-1], X[-1, -idx % h])
    assert np.array_equal(X[:-1], X[(idx[:, None] - idx + h // 2) % h, -idx % h])
    left, right = np.zeros((2, p), dtype=object)
    left[v] = X.sum(axis=1)
    np.add.at(right, (v[:, None] + u) % p, X)
    assert np.array_equal(left, right)
    assert np.array_equal(left[u], 3 * X[-1]) and left[0] == 3 * denominator
    # Approximate entries times a and phases times c, each within a unit.
    a, c = 2**29, 2**27
    assert np.max(np.abs(X)) <= denominator
    Y = ((a * X + denominator // 2) // denominator).astype(np.int64)
    bound = int(np.abs(Y).sum(axis=0).max())
    coefficient = a // h
    assert c * (bound + 4 * coefficient) < 2**59
    error = 2 * h * ((h + 1) * c + bound + 4 * coefficient)
    C = mf.cos_table(4 * p, c)
    assert np.max(np.abs(C)) <= c
    d = (idx - idx[:, None]) % h
    remain = set(range(1, p))
    freq = [0]
    while remain:
        j = min(remain)
        freq.append(j)
        remain -= {j * t % p for t in H}
    for j in freq:

        def block(shift):
            def part(t):
                return C[(4 * j * t + shift) % (4 * p)]

            # Real or imaginary part of F_j + coefficient/a n n*.
            W = part(u[:, None] * v) @ Y
            D = W[idx[:, None], d]
            D += coefficient * (part(0) - part(u[:, None]) - part(-u) + part(u[:, None] - u))
            return D

        dominates(block(0), block(-p), error)


def verify(p):
    assert p in (1801, 1933, 2089, 2281, 2341, 3457)
    assert all(p % q for q in range(2, isqrt(p) + 1))
    previous = mf.P, mf.HSIZE
    h = (p - 1) // 6
    try:
        mf.P, mf.HSIZE = p, h
        H = mf.group()
        ip, ix, _, E, b = mf.four(H)
    finally:
        mf.P, mf.HSIZE = previous
    path = Path(__file__).with_name("index6") / f"fourth_{p}.txt.xz"
    with lzma.open(path, "rt") as f:
        den, *coeff = map(int, f.read().split())
    x = np.array(coeff, dtype=object)
    assert den > 0 and np.array_equal(E.astype(object) @ x, b.astype(object) * den)
    log = {a: i for i, a in enumerate(H)}
    U = np.zeros((h, h), dtype=object)
    U.ravel()[ip // h] = x[ix]
    assert np.array_equal(U.ravel()[ip // h], x[ix])
    rem = set(range(1, p))
    triangle = np.zeros(h, dtype=object)
    while rem:
        r = min(rem)
        rem -= {r * t % p for t in H}
        N = sorted(t for t in H if (t - r) % p in log)
        M = np.array(
            [
                [U[log[z * pow(t, -1, p) % p], log[(1 - r * pow(t, -1, p)) % p]] for z in N]
                for t in N
            ],
            dtype=object,
        )
        if r == 1:
            triangle[[log[t] for t in N]] = M.sum(axis=1)
        else:
            assert np.all(M.sum(axis=1) == 0)
            M = len(N) * M + den
        D = den if r == 1 else den * len(N)
        assert np.max(np.abs(M)) * 2 < D
        R = ((M * 2**60 + D // 2) // D).astype(np.int64)
        dominates(R, np.zeros_like(R), len(N), 2**38)

    # K and T-K are circulants on H. Use a rational enclosure of cosine.
    K = U[:, 0]
    assert 3 * den <= h * K[0] and 9 * K[0] <= den
    T = triangle.copy()
    T[0] = 2 * den
    assert T.sum() == 6 * den and K.sum() == 3 * den
    period = lcm(h, 4)
    cos = mf.cos_table(period, 2**34).astype(object)
    for seq, k in ((K, 0), (T - 2 * K, 1)):
        assert np.array_equal(seq, seq[-np.arange(h) % h])
        ix = (np.arange(k, h // 2 + 1)[:, None] * np.arange(h)[None, :] * (period // h)) % period
        assert min(cos[ix] @ seq) > np.sum(abs(seq))

    # Entries with consecutive repetitions are pairs or triangles.
    X = np.zeros((h + 1, h), dtype=object)
    X[-1] = T
    for v in H:
        if (1 - v) % p in log:
            X[log[v], log[(1 - v) % p]] = triangle[log[v]]
        for u in H:
            if (1 - v - u) % p in log:
                X[log[v], log[u]] = 2 * U[log[(1 - v - u) % p], log[v]]
    global_gram(H, p, X, 2 * den)
    print(f"p={p} fourth-order moment witness verified, {len(x)} variables", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    import sys

    for prime in map(int, sys.argv[1:] or [1801, 1933, 2089, 2281, 2341, 3457]):
        verify(prime)
