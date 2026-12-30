from lift import *
import lzma, sys


def write(m, x, name):
    fixed = np.unique(m.blocks[0][:2].ravel())
    free = np.setdiff1d(np.arange(m.n), fixed)
    A = m.A[:, free].tocsr()
    # Equations for D0, E0 are fixed automatically, one for U0 is redundant.
    assert not A[1:3].nnz and A[3].nnz
    M = A[np.r_[0, 4 : A.shape[0]]].toarray()
    b = m.b[np.r_[0, 4 : A.shape[0]]]
    pivots = []
    R = M.copy()
    score = (np.abs(R)).sum(axis=0)
    units = (np.abs(R) == 1).sum(axis=0)
    for i in range(len(M)):
        if not units.max():
            break
        j = np.argmin(np.where(units > 0, score, 10**18))
        q = np.flatnonzero(R[:, j])
        k = q[np.argmin(np.abs(R[q, j]))]
        piv = R[k, j]
        if abs(piv) > 1:
            print("nonunit", len(M) - i, piv, len(q), np.max(abs(R)))
            break
        pivots.append(j)
        row = R[k].copy()
        score -= np.abs(R[q]).sum(axis=0)
        units -= (np.abs(R[q]) == 1).sum(axis=0)
        R[q] -= R[q, j, None] * (piv * row)
        score += np.abs(R[q]).sum(axis=0)
        units += (np.abs(R[q]) == 1).sum(axis=0)
    print("pivots", len(pivots), "of", len(M), "max R", np.max(abs(R)), flush=True)
    if len(pivots) < len(M):
        N = R[np.any(R, axis=1)]
        print("tail", N.shape)
        Q, T, ids = la.qr(N.astype(float), pivoting=True, mode="economic")
        pivots.extend(ids[: len(N)].tolist())
    P = M[:, pivots].astype(float)
    print(
        "det",
        np.linalg.slogdet(P),
        "norminv",
        np.linalg.norm(la.inv(P), np.inf),
        flush=True,
    )
    for divisor in [1, 2, 4, 8, 12, 24, 48, 96, 120]:
        den = m.h * (6000000000 // m.h // divisor) * divisor
        z = np.rint(x * (den // divisor)).astype(np.int64) * divisor
        z[fixed] = den // m.h
        r = (m.b * den - m.A @ z)[np.r_[0, 4 : A.shape[0]]]
        corr = la.solve(P, r)
        z[free[pivots]] += np.rint(corr).astype(np.int64)
        print(
            "den",
            den,
            "div",
            divisor,
            "max res",
            abs(m.A @ z - m.b * den).max(),
            "max delta",
            np.abs(z / den - x).max(),
            flush=True,
        )
        if np.all(m.A @ z == den * m.b):
            break
    assert np.all(m.A @ z == den * m.b)
    with lzma.open(name, "wt") as f:
        print(den, file=f)
        for k, j in sorted(m.names.items()):
            print(k, z[j], file=f)


if __name__ == "__main__":
    m = Setup(int(sys.argv[1]))
    x = np.load(sys.argv[2])
    write(m, x, sys.argv[3])
