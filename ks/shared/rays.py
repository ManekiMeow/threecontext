"""Add two families with maximal same-label exceptions."""

from lift import *


def build(m):
    h = m.h
    n = h // 2 + 1
    p = m.p
    loc = {t: i for i, t in enumerate(m.H)}
    N = sorted(t for t in m.H if (t - 1) % p in loc)
    H = np.array([loc[t] for t in N])
    offset = (H[None, :] - H[:, None]) % h
    a = []
    b = []
    c = []
    # D+, D-, U-, X, sqrt(2)*Y, Z
    # X=1-D0-2U0, Y=sqrt(2)(T-E0-F0), Z=Us+Fs-D0-U0-E0
    rows = [
        ((0, 0, -2, -2), (1, 2, 0, 0), 0),
        ((0, 0, -2, 1), (1, -1, 0, 0), 0),
        ((-1, 1, -1, 0), (0, 0, 1, -1), 0),
        ((-1, 0, -2, 0), (0, 0, 0, 0), 0),
        ((0, -2, 0, -2), (0, 0, 0, 0), 2),
        ((-1, -1, -1, 0), (0, 0, 1, 1), 0),
    ]

    def add(q, key, f):
        if f == 0:
            return
        a.extend(q.ravel())
        b.extend(key.ravel())
        c.extend([f] * key.size)

    for k, (A, B, t) in enumerate(rows):
        for j in range(4):
            add(k * n + np.arange(n), m.blocks[0][j, :n], A[j])
            add(k * n + offset[offset < n], m.blocks[1][j][offset < n], B[j])
        idx = np.where(m.tri[:n] >= 0)[0]
        add(k * n + idx, m.tri[idx], t)
    mat = sparse.csr_matrix((c, (a, b)), shape=(6 * n, m.n), dtype=np.int64)
    const = np.zeros((6, n), dtype=np.int64)
    const[3, 0] = 1
    return mat, const


def spectra(M):
    W = np.fft.hfft(M, axis=1)[:, : M.shape[1]]
    X, Y, Z = W[3:]
    return np.vstack((W[:3], 0.5 * (X + Z - np.hypot(X - Z, np.sqrt(2) * Y))))


def residual_summary(m, x):
    B, c = build(m)
    y = (B @ x).reshape(c.shape) + c
    w = spectra(y)
    print(
        "residual constant mode",
        w[:, 0],
        "min others",
        w[:, 1:].min(axis=1),
        flush=True,
    )


class Extra(Search):
    def __init__(self, m, k0=3.0, kt=0.1, ke=0.2, eps=1e-5, ee=None):
        super().__init__(m, k0=k0, kt=kt, eps=eps)
        self.ee = ee if ee is not None else eps
        self.B, self.const = build(m)
        self.ye = np.zeros_like(self.const, dtype=float)
        self.ke = ke
        n = self.const.shape[1]
        Q = self.B.multiply(self.iw).tocsr()
        K = (Q @ self.B.T).toarray()
        L = Q @ m.A.T
        active = np.flatnonzero(L.getnnz(axis=0))
        L = L[:, active].tocsr()
        K -= L @ (L @ self.C[np.ix_(active, active)]).T
        fac = np.full(self.const.shape, 0.5 / ke)
        fac[:, [0, -1]] = 1 / ke
        K[np.diag_indices_from(K)] += fac.ravel()
        self.W = la.cho_solve(la.cho_factor(K), np.eye(len(K)))
        self.QT = Q.T.tocsr()
        print("extra rows", len(K), "nnz", self.B.nnz, flush=True)

    def average(self):
        z = super().average()
        e = self.W @ ((self.ye - self.const).ravel() - self.B @ z)
        v = self.QT @ e
        return z + v - self.H @ (self.C @ (self.m.A @ v))

    def step_0(self, x, alpha):
        y = self.y[0]
        z = x[self.m.blocks[0]]
        a = z - y
        D, E, U, F = np.fft.rfft(z + a, axis=1).real
        B = np.stack((D + 2 * E, D - E, U + F, U - F))
        C = np.maximum(0, self.eps - B)
        C[:2] = -B[:2]
        C[:, 0] = np.array([3, 0, 0, 0]) - B[:, 0]
        W = np.stack(
            (
                (C[0] + 2 * C[1]) / 3,
                (C[0] - C[1]) / 3,
                (C[2] + C[3]) / 2,
                (C[2] - C[3]) / 2,
            )
        )
        e = a + np.fft.irfft(W, axis=1)
        y += alpha * e
        return np.linalg.norm(e), np.linalg.norm(y)

    def step_t(self, x, alpha):
        res, yn = super().step_t(x, alpha)
        y = self.ye
        z = (self.B @ x).reshape(y.shape) + self.const
        a = z - y
        w = np.fft.hfft(z + a, axis=1)[:, : y.shape[1]]
        X, Y, Z = w[3:]
        V = Y / np.sqrt(2)
        mat = np.array([[X, V], [V, Z]]).transpose(2, 0, 1)
        C, _ = psd(mat - self.ee * np.eye(2))
        corr = np.empty_like(w)
        corr[:3] = np.maximum(self.ee - w[:3], 0)
        corr[3:] = C[:, 0, 0], np.sqrt(2) * C[:, 0, 1], C[:, 1, 1]
        corr[:, 0] = -w[:, 0]
        e = a + np.fft.irfft(corr, axis=1)[:, : y.shape[1]]
        y += alpha * e
        return np.hypot(res, np.linalg.norm(e)), np.hypot(yn, np.linalg.norm(y))


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("p", type=int)
    a.add_argument("--prefix")
    a.add_argument("--k0", type=float, default=3.0)
    a.add_argument("--kt", type=float, default=0.1)
    a.add_argument("--ke", type=float, default=0.2)
    a.add_argument("--eps", type=float, default=1e-4)
    a.add_argument("--ee", type=float, default=None)
    a.add_argument("--n", type=int, default=500)
    a.add_argument("--alpha", type=float, default=1.6)
    a.add_argument("--interval", type=int, default=50)
    a.add_argument("--show", default="")
    o = a.parse_args()
    m = Setup(o.p)
    if o.show:
        residual_summary(m, np.load(o.show))
        sys.exit(0)
    s = Extra(m, k0=o.k0, kt=o.kt, ke=o.ke, eps=o.eps, ee=o.ee)
    x = s.iterate(o.n, o.prefix or "extra%d" % o.p, alpha=o.alpha, interval=o.interval)
    residual_summary(m, x)
    m.summary(x)
