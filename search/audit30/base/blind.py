"""Checks of blind.md. Built without source or proof notes.

All 30 formal vectors use a non-positive Hermitian form over a finite
field. Arithmetic is exact: complex128 holds Gaussian integers, each
matrix product has at most 30 terms, entries reduced modulo 65519 before
products. Positivity is not tested by this specialization.
"""

import itertools
import numpy as np

M = 65519  # prime, 3 mod 4


def red(t):
    return np.real(t) % M + 1j * (np.imag(t) % M)


def times(*args):
    a = red(args[0])
    for b in args[1:]:
        a = red(a @ red(b))
    return a


def eq(a, b):
    assert (red(np.asarray(a) - np.asarray(b)) == 0).all()


contexts = tuple(np.arange(10 * s, 10 * s + 10) for s in range(3))


def example(seed, sizes):
    gen = np.random.default_rng(seed)
    nums = np.array([40, 41, 39, 42, 38, 40, 41, 39, 41, 42])
    z = pow(int(nums @ nums), -1, M)
    v = np.concatenate([gen.permutation(nums) for _ in contexts])
    p = v**2 * z % M
    H = np.diag(p + 0j)
    adjacency = np.zeros((30, 30), dtype=bool)
    # Forward cyclic offsets fill the complement of all paths the other
    # way. The sum of one offset from each group is between 1 and 9.
    assert sum(sizes) == 11 and min(sizes) >= 2
    for A, B, d, t in zip(contexts, contexts[1:] + contexts[:1], sizes, (0, 0, 1)):
        G = np.zeros((10, 10), complex)
        for i in range(10):
            for k in range(t, t + d):
                j = (i + k) % 10
                adjacency[A[i], B[j]] = adjacency[B[j], A[i]] = True
                G[i, j] = complex(*gen.integers(30, 200, 2))
        # A spanning tree solves both marginals with the prescribed weights.
        for i in range(10):
            j = (i + t) % 10
            G[i, j] += p[B[j]] - sum(G[:, j])
            G[i, (j + 1) % 10] += p[A[i]] - sum(G[i])
        eq(G.sum(axis=0), p[B])
        eq(G.sum(axis=1), p[A])
        H[np.ix_(A, B)] = G
        H[np.ix_(B, A)] = G.T.conj()
    return red(H), adjacency, p, v, z


def check(seed, sizes):
    H, N, p, v, z = example(seed, sizes)
    powers = np.array([pow(int(x), -1, M) for x in p])
    psi = np.r_[np.ones(10), np.zeros(20)]
    E = np.eye(30)
    P = [red(E[:, X] * powers[X] @ H[X]) for X in contexts]
    F = sum(P)
    Pi = red(np.outer(psi, p))
    W = times(2 * F - 3 * E, 2 * F - 3 * E) - 9 * Pi

    def bracket(v, w):
        return times(np.conj(v).T, H, w)

    eq(times(H, psi), p)
    eq(np.diag(times(H, W)), p * (1 - 9 * p))
    Q = D = C = 0
    for a, b, c in itertools.permutations(range(3)):
        A, B, T = contexts[a], contexts[b], contexts[c]
        X, Y, Z = P[a], P[b], P[c]
        eq(times(X, X), X)
        eq(times(X, psi), E[:, A].sum(axis=1))
        eq(np.trace(times(X, Y, Z)), 0)
        Q += np.trace(times(X, Y))
        D += np.trace(times(X, Y, X, Y))
        C += np.trace(times(X, Y, X, Z))
        for i in A:
            f = E[i]
            eq((N[B][:, T][N[i, B]][:, N[i, T]]).sum(), 0)
            bvec = N[i] * np.isin(np.arange(30), B)
            cvec = N[i] * np.isin(np.arange(30), T)
            r = psi - bvec - cvec
            equi = np.column_stack([bvec, cvec, r])
            eq(bracket(equi, equi), np.diag(equi.T @ p))
            eq(bracket(equi, f), np.array([1, 1, -1]) * p[i])
            eq(bracket(Y[:, i], Z[:, i]), 0)
            eq(bracket(Y[:, i], r), 0)
            eq(bracket(Y[:, i], bvec), p[i])
            eq(
                sum(sum(N[j, B] & N[i, B]) for j in A if i != j),
                sum(sum(N[k, A]) - 1 for k in B if N[i, k]),
            )
            eq(
                sum(sum(p[T] * N[j, T]) for j in B if N[i, j]),
                sum(p[k] * sum(N[k, B] & N[i, B]) for k in T if not N[i, k]),
            )
        for target in [A, T]:
            U = times(H, Y)[np.ix_(A, target)]
            eq(U.sum(axis=1), p[A])
            eq(U[(N[A][:, B].astype(int) @ N[B][:, target]) == 0], 0)
            sq = red(U * U.conj())
            eq(
                np.sum(red(sq * powers[A, None]) * powers[None, target]),
                np.trace(times(X, Y, X if target is A else Z, Y)),
            )
    for k, target in enumerate((30, 30 + Q, 30 + 3 * Q, 30 + 6 * Q + D + 2 * C), 1):
        eq(np.trace(times(*([F] * k))), target)
    eq(np.trace(times(F, W)), 3)
    eq(np.trace(times(F, F, W)), 4 * D + 8 * C - 3 * Q - 51)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for s, sizes in enumerate(((3, 4, 4), (2, 3, 6), (5, 4, 2), (4, 2, 5))):
        check(s, sizes)
        print("pass", s, sizes)
