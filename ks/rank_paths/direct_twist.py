"""Independent integer expansion check using NumPy and the sign list."""

from itertools import combinations
import numpy as np
from twist_check import BLOCKS, NEGATIVE, SECTORS, check


def verify():
    check()
    # H is the coordinate matrix times sqrt(2), so U is the Gram times 2.
    H = np.zeros((6, 24), dtype=np.int64)
    for a in SECTORS:
        i, j = (k for k, b in enumerate(BLOCKS) if a in b)
        H[[i, j], 2*a:2*a+2] = [[1, 1], [1, -1]]
    U = H.T @ H
    assert np.array_equal(U @ U, 8*U)
    signs = np.ones((24, 24, 24), dtype=np.int64)
    for x, y, z in np.ndindex(signs.shape):
        if tuple(sorted((x//2, y//2, z//2))) in NEGATIVE:
            signs[x, y, z] = -1
    V = U[:, :, None] * U[None, :, :] * signs
    W = np.einsum("abc,adc->abcd", V, V)
    assert np.array_equal(W, W.transpose(1, 2, 3, 0))

    terms = [(-1, 3, 22), (1, 3, 23), (1, 7, 4), (-1, 7, 5),
             (-1, 16, 8), (1, 17, 8), (-1, 17, 9)]
    value = sum(m*n*W[b, a, c, d] for m, a, b in terms for n, c, d in terms)
    assert value == -4  # W stores sixteen times the traces.
    print("ordered pair obstruction, 16 times the trace", value)

    # A sector clique corresponds to disjoint pairs of coordinates.
    endpoints = []
    full = 0
    for size in range(4):
        for deleted in combinations(SECTORS, size):
            cols = [i for a in deleted for i in (2*a, 2*a+1)]
            coords = np.flatnonzero(H[:, cols].any(axis=1))
            if len(coords) != 2 * size:
                continue
            if size == 3:
                full += 1
                assert np.array_equal(V[:, cols, :].sum(axis=1), 2*U)
            active = sorted(set(range(6)) - set(coords))
            L = H[active].T @ H[active]
            # Use cover 0 to represent the identity.
            M = W[:, :, :6, :].sum(axis=2) - W[:, :, cols, :].sum(axis=2)
            predicted = 2*U[:, :, None]*U[:, None, :]*signs*L[None, :, :]
            assert np.array_equal(M, predicted)
            endpoints.append((cols, M, L))
    for _, M, L in endpoints:
        for cols, _, K in endpoints:
            actual = M[:6].sum(axis=0) - M[cols].sum(axis=0)
            assert np.array_equal(actual, 4*K*L)
    print(f"{full} full cliques, {len(endpoints)} whole-sector remainders")
    print("Cyclicity, full sums and both residual formulas checked")


if __name__ == "__main__":
    verify()
