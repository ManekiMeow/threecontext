"""Both residual endpoint cliques with the same exceptional label 0.

Additional integer tests, callable from verify_ray.py.
"""

import numpy as np


def gram(W, groups):
    n, _, h = W.shape
    assert n <= 19 and h <= 576
    assert np.max(np.abs(W)) < 2**42
    assert np.array_equal(W, W.transpose(1, 0, 2)[:, :, -np.arange(h) % h])
    # Contrasts of full rows among the surviving middle vertices are kernel.
    lift = 4 * np.equal.outer(groups, groups).astype(np.int64) - 1
    assert not np.any(W.sum(axis=2) @ lift)
    X = (W + 10000000 * lift[:, :, None]) * 2**17
    # Use Cholesky and the FFT solely to propose integer circulant factors.
    Y = np.fft.rfft(X, axis=2).transpose(2, 0, 1)
    L = np.linalg.cholesky(Y - 2.0**46 * np.eye(n)[None, :, :])
    B = np.fft.irfft(L.transpose(1, 2, 0), axis=2)
    assert np.max(np.abs(B)) < 2**32
    Z = np.rint(B).astype(np.int64)
    assert max(sum(int(e) ** 2 for e in row.ravel()) for row in Z) < 2**60
    # Integral circular cross-correlations. Cauchy-Schwarz bounds each
    # complete and partial sum in absolute value by 2**60.
    rev = -np.arange(h) % h
    for i in range(n):
        for j in range(i + 1):
            values = X[i, j]
            for k in range(n):
                if not Z[i, k].any() or not Z[j, k].any():
                    continue
                q = np.convolve(Z[i, k], Z[j, k, rev])
                values -= q[:h]
                values[:-1] -= q[h:]
            X[j, i] = values[rev]
    gap = min(
        2 * int(row[i, 0]) - sum(abs(int(e)) for e in row.ravel())
        for i, row in enumerate(X)
    )
    assert gap > 0, gap
    return gap


def collect(p, H, r, S, D, E, U, F):
    # For endpoints with original labels a,a+g*r, g in H, let t=a/g.
    # After normalization, an intermediate label v is in H or is zero iff
    # v+t is in H or is zero, respectively.
    R = {}
    # For r=0 and the Fourier seed, y is a coset representative and g=1.
    # Only these few starting labels can be queried.
    if r == 0:
        t = []
        rem = set(range(1, p))
        while rem:
            u = min(rem)
            t.append(u)
            rem -= {u * v % p for v in H}
        t = np.array(t)
    else:
        t = np.arange(p)
    loc = (t[:, None] + np.array(S)[None, :]) % p
    yes = np.zeros(p, dtype=np.int64)
    yes[sorted(H)] = 1
    b = (loc == 0).astype(np.int64)
    g = yes[loc] + b
    for eq, A, B in ((1, D, E), (0, U, F)):
        cnt = 2 + eq
        total = A + (cnt - 1) * B
        # The identity column is A*1 by completeness.
        tv = A.sum(axis=1)
        q = tv.sum()
        gb = (g * (b @ total)).sum(axis=1)
        bb = (b * (b @ total)).sum(axis=1)
        gxg = (g * (g @ (A - B))).sum(axis=1)
        gBg = (g * (g @ B)).sum(axis=1)
        tg = g @ tv
        tb = b @ tv
        # i,j say whether the two majority rows are free (not endpoint rows).
        for i in (0, 1):
            for j in (0, 1):
                for same in (0, 1):
                    R[r, eq, i, j, same] = np.zeros(p, dtype=np.int64)
                    R[r, eq, i, j, same][t] = (
                        (i * j) * (same * gxg + gBg)
                        - (i + j) * gb
                        + cnt * bb
                        + (1 - i) * (j * tg - cnt * tb)
                        + (1 - j) * (i * tg - cnt * tb)
                        + (1 - i) * (1 - j) * q
                    )
    return R


def both(p, H, reps, R):
    h = len(H)
    gen = next(g for g in sorted(H) if len({pow(g, i, p) for i in range(h)}) == h)
    powers = np.array([pow(gen, i, p) for i in range(h)])
    labels = np.zeros(p, dtype=np.int64)
    inverse = np.ones(p, dtype=np.int64)
    for r in reps:
        if not r:
            continue
        labels[powers * r % p] = r
        inverse[powers * r % p] = powers[-np.arange(h) % h]
    assert set(labels) == set(reps)
    gap = 2**60
    for j in (0, 1):
        keep = [
            (k, t) for k in range(4) for t in reps if t and (t == 1 or k not in (0, j))
        ]
        n = len(keep)
        W = np.empty((n, n, h), np.int64)
        for k, (u, y) in enumerate(keep):
            for l, (v, t) in enumerate(keep):
                z = (powers * t - y) % p
                for r in reps:
                    a = np.flatnonzero(labels[z] == r)
                    key = (
                        r,
                        int(u == v),
                        int(0 not in (u, v)),
                        int(j not in (u, v)),
                        int(j == 0),
                    )
                    W[k, l, a] = R[key][inverse[z[a]] * y % p]
        gap = min(gap, gram(W, [a for a, _ in keep]))
    return gap
