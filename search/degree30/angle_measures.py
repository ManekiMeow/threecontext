"""Moments on the positive and negative principal spaces of the opposite pair.

Call apply(s, entry, dim=...) after rootwords.apply. Uses integer
coefficients. The prefix 'four' variables all have absolute value <= 1.
"""

from functools import lru_cache

from model import Form, total


@lru_cache(None)
def power(j):
    # L^j + L^(j-1) is the sum of the two alternating words of length j.
    terms = [("", (-1) ** j)]
    for k in range(1, j + 1):
        for key in ("bc", "cb"):
            terms.append(((key * k)[:k], (-1) ** (j - k)))
    return terms


def hausdorff(s, m):
    """Moments 0,...,6 on [0,1]."""
    s.blocks.append([[m[i + j] for i in range(4)] for j in range(4)])
    s.blocks.append([[m[i + j + 1] - m[i + j + 2] for i in range(3)] for j in range(3)])


def apply(s, entry, *, dim=False):
    from curvature import tables

    t = tables(s)[3]
    Q = 32 * s.var("four", "sum", "Q")
    return build(s, entry, t, Q, dim=dim)


def build(s, entry, t, Q, *, dim=False):
    def var(*key):
        return 10 * s.var("four", "principal", *key)

    def W(d, w):
        return 10 * entry(d, w) - t[d]

    def row(d, j):
        return total(sign * W(d, w) for w, sign in power(j))

    ds = sorted(t)
    mu = [9 * s.one]
    for j in range(1, 7):
        if j % 2:
            mu.append(var("mu", j))
        else:
            mu.append(total(W(d, ("ba" * (j // 2))[:-1]) for d in ds))
    hausdorff(s, mu)
    # q = mu2-mu1 + 9/4; 4T=4Q-78. Use sqrt(2) >= 7/5.
    q4 = 4 * (mu[2] - mu[1]) + 9 * s.one
    s.pos.append(s.one - q4)
    T4 = 4 * Q - 78 * s.one
    s.pos.append(5 * (T4 - 2 * q4) - 7 * (T4 - 2 * s.one))
    if dim:
        s.pos.append(5 * (T4 - 2 * q4) + 7 * (T4 - 2 * s.one))

    # First sign 0 means positive, 1 means negative.
    pos, neg = [Form() for _ in range(7)], [Form() for _ in range(7)]
    extra = Form()
    for d in ds:
        if d > d[::-1]:
            continue
        mult = 1 if d == d[::-1] else 2
        e = Form() if dim else var("extra", d)
        if not dim:
            s.pos.append(e)
            extra.add(e, mult)
        a, b = ([var(name, d, j) for j in range(7)] for name in ("pos", "neg"))
        for j in range(7):
            s.eq.append(a[j] + ((-1) ** j) * (b[j] + e) - row(d, j))
            pos[j].add(a[j], mult)
            neg[j].add(b[j], mult)
        hausdorff(s, a)
        hausdorff(s, b)
        if mult == 1:
            continue
        # r_j is twice the real signed cross moment. D=B-C anticommutes
        # with L and D^2=1-L^2. The even entries are direct word moments.
        r = []
        for j in range(5):
            if j % 2:
                r.append(var("cross", d, j))
            else:
                r.append(total(sign * (W(d, "b" + w) - W(d, "c" + w)) for w, sign in power(j)))
        for x, y in ((a, b), (b, a)):
            blocks = (
                ([2 * (x[j] - x[j + 2]) for j in range(5)], r),
                (r, [2 * y[j] for j in range(5)]),
            )
            for shift in (0, 1):
                indices = [(u, i) for u in range(2) for i in range(3 - shift)]

                def entry0(u, i, v, j, shift=shift):
                    h = blocks[u][v]
                    return h[i + j] if not shift else h[i + j + 1] - h[i + j + 2]

                s.blocks.append([[entry0(u, i, v, j) for u, i in indices] for v, j in indices])
    hausdorff(s, [x - y for x, y in zip(mu, pos)])
    hausdorff(s, [x - y for x, y in zip(mu, neg)])
    for m in neg:
        m.add(extra)

    # Joint measure on two spectral coordinates. For arbitrary dimension
    # pad the reduced space by unused directions to dimension 27.
    full = mu, [x + (0 if dim else 9) * s.one for x in mu]
    partial = pos, neg

    @lru_cache(None)
    def K(a, b, i, j, comp=False):
        if (a, b, i, j) > (b, a, j, i):
            return K(b, a, j, i, comp)
        x = var("kernel", a, b, i, j)
        if a == b and comp:
            x = x + full[a][i + j] - 2 * partial[a][i + j]
        return x

    for a in range(2):
        for i in range(6):
            s.eq.append(K(a, 0, i, 0) + K(a, 1, i, 0) - partial[a][i])

    def bil(i, j):
        return total(
            h * k * W(d, x + "a" + y) for x, h in power(i) for y, k in power(j) for d in ds
        )

    for i, j in ((1, 1), (1, 2), (1, 3), (1, 4), (2, 2), (2, 3)):
        s.eq.append(
            total((((-1) ** (a * i + b * j)) * K(a, b, i, j)) for a in range(2) for b in range(2))
            - bil(i, j)
        )

    # Gram of P f(L) P and the counterpart with I-P, split by sign.
    for comp in (False, True):
        keys = [(a, i) for a in range(2) for i in range(3)]
        s.blocks.append([[K(a, b, i, j, comp) for b, j in keys] for a, i in keys])

    # Signed blocks are moments of nonnegative measures on [0,1]^2.
    for a, b in ((0, 0), (0, 1), (1, 1)):
        for comp in ((False, True) if a == b else (False,)):
            keys = [(i, j) for i in range(3) for j in range(3 - i)]
            for di, dj in ((1, 0), (0, 1)) if a != b else ((1, 0),):
                for top in (False, True):

                    def coeff(i, j, top=top, di=di, dj=dj, a=a, b=b, comp=comp):
                        x = K(a, b, i + di, j + dj, comp)
                        return K(a, b, i, j, comp) - x if top else x

                    s.blocks.append([[coeff(i + k, j + l) for k, l in keys] for i, j in keys])
