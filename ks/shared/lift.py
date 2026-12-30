"""Numerical feasibility of labelled single-projector endpoint matrices at t=p.

Four rows and p labels. Any two vertices in distinct rows have contact iff
their label difference is a sixth power. We normalize moments by h=|H|,
so [v]=h, [xy]=1 on contacts. Every consecutive pair in our nontrivial
four-letter words is a contact. The diagonal matching of row colours
defines D,E,E',F in order same/same, same/different, different/same,
different/different. Row label choices are freely permutable.
"""

import numpy as np
from scipy import sparse
import scipy.linalg as la
import argparse, sys, time, os


class Setup:
    def __init__(self, p):
        h = (p - 1) // 6
        H = {pow(t, 6, p) for t in range(1, p)}
        assert len(H) == h and p - 1 in H
        g = next(t for t in sorted(H) if len({pow(t, i, p) for i in range(h)}) == h)
        self.H = Ht = [pow(g, i, p) for i in range(h)]
        assert set(Ht) == H
        self.p = p
        self.h = h
        inv = {a: pow(a, -1, p) for a in H}

        def canonical(v, typ=-1):
            # Reversal x,w,z,y keeps first and second opposite pairs fixed.
            mi = p**4
            for u in (v, (v[0],) + v[:0:-1]):
                for i in range(len(u)):
                    s = u[i:] + u[:i]
                    a = inv[(s[1] - s[0]) % p]
                    key = (s[2] - s[0]) * a % p
                    if typ != -1:
                        ty = typ if i % 2 == 0 else (0, 2, 1, 3)[typ]
                        key = p + (key * p + (s[3] - s[0]) * a % p) * 4 + ty
                    mi = min(mi, key)
            return mi

        self.names = names = {}

        def index(v, typ=-1):
            key = canonical(v, typ)
            return names.setdefault(key, len(names))

        self.tri = tri = np.array(
            [index((0, 1, t)) if (t - 1) % p in H else -1 for t in Ht]
        )
        T = [t for t in H if (t - 1) % p in H]
        assert all((u - v) % p not in H for u in T for v in T)
        print("p,h,lambda", p, h, len(T), flush=True)
        self.eq = eq = {}

        def add(row, t=-1, b=0):
            k = (tuple(sorted(map(int, row))), int(t), int(b))
            eq[k] = len(eq)

        add(tri[tri >= 0], b=1)
        self.blocks = {}
        self.reflect = {}
        unused = set(range(p))
        self.R = []
        while unused:
            r = min(unused)
            unused -= {r * t % p for t in H}
            self.R.append(r)
            N = Ht if not r else sorted(t for t in H if (t - r) % p in H)
            if r:
                loc = {t: i for i, t in enumerate(N)}
                self.reflect[r] = np.array([loc[(r - t) % p] for t in N])
            four = np.array(
                [
                    [[index((0, t, r, u), j) for u in N] for t in (N if r else [1])]
                    for j in range(4)
                ]
            )
            if r:
                assert np.array_equal(four, four.transpose(0, 2, 1))
                rr = self.reflect[r]
                assert np.array_equal(four, four[:, rr][:, :, rr])
            else:
                four = four[:, 0, :]
                assert np.array_equal(four, four[:, -np.arange(h) % h])
            self.blocks[r] = four
            for j in range(4):
                if not r:
                    add(four[j], b=int(j <= 1))
                else:
                    for t, row in zip(N, four[j]):
                        triid = index((0, t, r)) if j >= 2 and r == 1 else -1
                        add(row, t=triid)
        self.n = len(names)
        a = []
        b = []
        c = []
        z = []
        for i, (row, t, rhs) in enumerate(eq):
            a.extend([i] * len(row))
            b.extend(row)
            c.extend([1] * len(row))
            if t >= 0:
                a.append(i)
                b.append(t)
                c.append(-1)
            z.append(rhs)
        self.A = sparse.csr_matrix((c, (a, b)), shape=(len(eq), self.n), dtype=np.int64)
        self.b = np.array(z, dtype=np.int64)
        print(
            "variables",
            self.n,
            "rows",
            len(eq),
            "nnz",
            self.A.nnz,
            "block sizes",
            [(r, len(self.blocks[r][0])) for r in self.R],
            flush=True,
        )

    def spectrum(self, x):
        z = self.blocks[0]
        tri = self.tri
        W = np.fft.fft(np.where(tri >= 0, x[tri], 0)).real
        A, B, C, D = np.fft.fft(x[z], axis=1).real
        out = {
            "T+": 1 + 2 * W,
            "T-": 1 - W,
            "0D+": A + 2 * B,
            "0D-": A - B,
            "0F+": C + D,
            "0F-": C - D,
        }
        for r in self.R[1:]:
            a, b, c, d = x[self.blocks[r]]
            for M, k in zip((a + 2 * b, a - b, c + d, c - d), ("D+", "D-", "F+", "F-")):
                out[str(r) + k] = la.eigvalsh(M, check_finite=False)
        return out

    def summary(self, x):
        print("Err", np.abs(self.A @ x - self.b).max(), "xmax", np.abs(x).max())
        for k, w in self.spectrum(x).items():
            print(k, np.round(np.sort(w)[:3], 10), max(w), flush=True)


class Sym:
    """Compress symmetric matrices invariant under a common reflection."""

    def __init__(self, rr):
        a, b = (
            np.where(rr > np.arange(len(rr)))[0],
            np.where(rr == np.arange(len(rr)))[0],
        )
        m = len(a)
        n = m + len(b)
        assert m * 2 + len(b) == len(rr)
        self.i = np.r_[a, b]
        self.j = rr[self.i]
        self.m = m
        self.ii = np.ix_(self.i, self.i)
        self.ij = np.ix_(self.i, self.j)
        self.ji = np.ix_(self.j, self.i)
        self.jj = np.ix_(self.j, self.j)
        self.mult = np.ones((n, n))
        self.mult[m:, :] /= np.sqrt(2)
        self.mult[:, m:] /= np.sqrt(2)
        self.ones = np.sqrt(2 * np.diag(self.mult))
        self.P = np.eye(n) - np.outer(self.ones, self.ones) / len(rr)

    def split(self, X):
        a = X[(..., *self.ii)]
        b = X[(..., *self.ij)]
        return (a + b) * self.mult, (a - b)[:, : self.m, : self.m]

    def join(self, A, B):
        n = A.shape[1] + self.m
        X = np.empty((len(A), n, n))
        a = A / (2 * self.mult)
        b = a.copy()
        a[:, : self.m, : self.m] += 0.5 * B
        b[:, : self.m, : self.m] -= 0.5 * B
        X[(..., *self.ii)] = a
        X[(..., *self.ij)] = b
        X[(..., *self.ji)] = b
        X[(..., *self.jj)] = a
        return X


def psd(X):
    w, V = np.linalg.eigh(X)
    return (V * np.maximum(-w, 0)[:, None, :]) @ V.transpose(0, 2, 1), w.min()


class Search:
    """Douglas-Rachford on affine consistency vs product of PSD cones."""

    def __init__(self, model, k0=2.0, kt=0.1, eps=1e-6):
        self.m = m = model
        self.k0 = k0
        self.kt = kt
        self.eps = eps
        self.sym = {r: Sym(m.reflect[r]) for r in m.R[1:]}
        self.key = {r: m.blocks[r].ravel() for r in m.R}
        self.trikey = m.tri[m.tri >= 0]
        self.mult0 = np.array([1.0, 2.0, 2.0, 2.0])
        self.mult = np.array([1.0, 2.0, 2.0, 2.0])
        self.triw = kt
        self.trit = np.zeros(m.h)
        weight = np.bincount(self.trikey, minlength=m.n) * self.triw
        for r in m.R:
            n = m.blocks[r][0].size
            weight += np.bincount(
                self.key[r],
                weights=np.repeat(self.mult * (k0 if r == 0 else 1), n),
                minlength=m.n,
            )
        assert weight.min() > 0
        self.iw = 1.0 / weight
        self.H = m.A.multiply(self.iw).tocsr().T.tocsr()
        K = (m.A @ self.H).toarray()
        d = np.sqrt(K.diagonal())
        w, Q = la.eigh(K / d[:, None] / d[None, :])
        self.rank = (w > 1e-10).sum()
        print("affine rank", self.rank, "small eig", w[w > 1e-10].min(), flush=True)
        C = Q[:, w > 1e-10] / np.sqrt(w[w > 1e-10])[None, :] / d[:, None]
        self.C = C @ C.T
        self.init()

    def init(self):
        m = self.m
        self.y = {r: np.zeros_like(m.blocks[r], float) for r in m.R}
        self.yt = np.zeros(m.h)

    def affine(self, x):
        return x + self.H @ (self.C @ (self.m.b - self.m.A @ x))

    def average(self):
        m = self.m
        z = np.bincount(
            self.trikey, weights=self.yt[m.tri >= 0] * self.triw, minlength=m.n
        )
        for r in m.R:
            y = self.y[r]
            fac = self.mult0[:, None] * self.k0 if r == 0 else self.mult[:, None, None]
            z += np.bincount(self.key[r], weights=(y * fac).ravel(), minlength=m.n)
        return self.affine(z * self.iw)

    def step_t(self, x, alpha):
        m = self.m
        self.trit[m.tri >= 0] = x[self.trikey]
        a = self.trit - self.yt
        y = np.fft.rfft(self.trit + a).real
        yc = np.clip(y, -0.5 + self.eps, 1 - self.eps)
        yc[0] = 1
        e = np.fft.irfft(yc - y) + a
        self.yt += alpha * e
        return np.linalg.norm(e), np.linalg.norm(self.yt)

    def step_0(self, x, alpha):
        y = self.y[0]
        z = x[self.m.blocks[0]]
        a = z - y
        D, E, U, F = np.fft.rfft(z + a, axis=1).real
        B = np.stack((D + 2 * E, D - E, U + F, U - F))
        C = np.maximum(0, self.eps - B)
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

    def step_r(self, r, x, alpha):
        y = self.y[r]
        z = x[self.m.blocks[r]]
        a = z - y
        D, E, U, F = z + a
        M = np.stack((D + 2 * E, D - E, U + F, U - F))
        s = self.sym[r]
        A, B = s.split(M)
        A -= self.eps * s.P
        if r == 1:
            A[2] -= self.eps * (np.eye(len(A[2])) - s.P)
        B -= self.eps * np.eye(s.m)
        C, _ = psd(A)
        T, _ = psd(B)
        correction = s.join(C, T)
        c, d, f, g = correction
        e = a + np.stack(((c + 2 * d) / 3, (c - d) / 3, (f + g) / 2, (f - g) / 2))
        y += alpha * e
        return np.linalg.norm(e), np.linalg.norm(y)

    def iterate(self, n, prefix, alpha=1.6, interval=100, tol=1e-11):
        m = self.m
        t0 = time.time()
        for i in range(n):
            x = self.average()
            err = [self.step_t(x, alpha), self.step_0(x, alpha)] + [
                self.step_r(r, x, alpha) for r in m.R[1:]
            ]
            residual, yn = np.linalg.norm(err, axis=0)
            if i % interval == 0 or residual < tol or i + 1 == n:
                w = m.spectrum(x)
                neg = {k: z.min() for k, z in w.items()}
                print(
                    "iter %5d %.2fs res %.4g yn %.4g eig %.6g@%s max %.6g eql %.5g"
                    % (
                        i,
                        time.time() - t0,
                        residual,
                        yn,
                        min(neg.values()),
                        min(neg, key=neg.get),
                        np.abs(x).max(),
                        np.abs(m.A @ x - m.b).max(),
                    ),
                    flush=True,
                )
                np.save(prefix + ".npy", x)
                if residual < tol:
                    break
        return x


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("p", type=int)
    a.add_argument("--prefix")
    a.add_argument("--k0", type=float, default=3.0)
    a.add_argument("--kt", type=float, default=0.1)
    a.add_argument("--eps", type=float, default=1e-6)
    a.add_argument("--n", type=int, default=3000)
    a.add_argument("--alpha", type=float, default=1.6)
    a.add_argument("--interval", type=int, default=100)
    a.add_argument("--show", default="")
    o = a.parse_args()
    m = Setup(o.p)
    if o.show:
        m.summary(np.load(o.show))
        sys.exit(0)
    s = Search(m, k0=o.k0, kt=o.kt, eps=o.eps)
    x = s.iterate(o.n, o.prefix or "lift%d" % o.p, alpha=o.alpha, interval=o.interval)
    m.summary(x)
