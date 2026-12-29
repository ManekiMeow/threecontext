"""Small exact checks in the projection algebra, independent of generator rows.

All coefficients are integers. Words are kept noncommutative. The only
diagonal zero for a triangle is BC between equal root events. At a directed
pair the support rule is applied only to the actual edge or nonedge.
"""

from itertools import permutations, product


def normalized(w):
    if "J" in w:
        return "J"
    return "".join(c for k, c in enumerate(w) if not k or c != w[k - 1])


class Words(dict):
    @classmethod
    def collect(cls, items):
        r = cls()
        for w, c in items:
            r[w] = r.get(w, 0) + c
        return cls((w, c) for w, c in r.items() if c != 0)

    def __add__(self, x):
        return Words.collect([*self.items(), *x.items()])

    def __sub__(self, x):
        return self + (-1) * x

    def __rmul__(self, c):
        assert type(c) is int
        return Words.collect((w, c * a) for w, a in self.items())

    def __mul__(self, x):
        return Words.collect(
            (normalized(w + v), a * b) for w, a in self.items() for v, b in x.items()
        )

    def star(self):
        return Words({w[::-1]: c for w, c in self.items()})

    def swap(self, a, b):
        t = str.maketrans(a + b, b + a)
        return Words({w.translate(t): c for w, c in self.items()})


def letter(w):
    return Words({w: 1})


I, A, B, C, J = map(letter, ["", "a", "b", "c", "J"])
F = A + B + C
S = 2 * F - 3 * I - 3 * J
T = S * S
T0 = T + 9 * J


def diagonal(X):
    """Real diagonal at i in A."""

    def reduce():
        for w, c in (A * X * A).items():
            if w not in ("abca", "acba"):
                yield min(w, w[::-1]), c

    return Words.collect(reduce())


def directed(X, edge):
    """Complex matrix element between root i in A and partner j in B."""
    drop = "bca" if edge else "ba"
    return Words.collect((w, c) for w, c in (B * X * A).items() if w != drop)


def trace(X):
    """Real trace averaged over six orders. No weighted root inserted."""

    def cyclic(w):
        if len(w) > 1 and w[-1] == w[0]:
            w = w[:-1]
        return min(
            (v[k:] + v[:k]).translate(str.maketrans("abc", "".join(P)))
            for P in permutations("abc")
            for v in (w, w[::-1])
            for k in range(len(v))
        )

    return Words.collect((cyclic(w), c) for w, c in X.items())


def at_root():
    assert S * J == J * S == {}
    assert T == 4 * F * F - 12 * F + 9 * I - 9 * J
    assert A * T * A == A - 9 * J + 4 * A * (B * C + C * B) * A
    assert B * T * A == (-3) * B * A - 9 * J + 4 * B * (A * B + A * C + C * B) * A
    assert diagonal(T) == diagonal(I - 9 * J)
    assert diagonal(T0 * A * T0) == diagonal(T * A * T + 81 * J)
    assert diagonal(T0 * A * T0) == diagonal(T0 * (I + 4 * A * B * C + 4 * A * C * B))
    u, v, z, w = B, C, C * B, B * C
    k, l, h = u * A * u, v * A * v, u * A * v
    eta, theta, xi = z.star() * z, w.star() * w, z.star() * w
    beta, gamma = u * A * z, u * A * w
    betap, gammap = v * A * w, v * A * z
    assert diagonal(T * A * u) == diagonal(u - 9 * J + 4 * (beta + gamma))
    assert trace(A * beta) == trace(A * gamma) == trace(A * xi)
    assert trace(A * T * A * B) == trace(A * B - 9 * J + 8 * A * xi)
    # Ordinary Gram used to construct all residual Gram matrices.
    cols = (I, u, v, z, w, J, A * u, A * v)
    O = Words()
    table = [
        [I, u, v, O, O, J, u, v],
        [u, O, eta, O, J, k, h],
        [v, O, theta, J, h, l],
        [eta, xi, J, beta, gammap],
        [theta, J, gamma, betap],
        [J, J, J],
        [k, h],
        [l],
    ]
    for i, x in enumerate(cols):
        for j, y in enumerate(cols[i:]):
            assert diagonal(x.star() * y) == diagonal(table[i][j]), (i, j)
    # Each projection has been inserted on its own side only.
    for X, Y in product((B, C), repeat=2):
        Xp, Yp = F - A - X, F - A - Y
        lhs = X * S * S * Y
        rhs = X * (I + 4 * Xp * Yp - 2 * (Xp + Yp) + 4 * (Xp * A + A * Yp)) * Y - 9 * J
        assert lhs == rhs
    # Mixed incidence, with the direct (n,m) contraction equal to zero.
    assert B * T * C == (-3) * B * C - 9 * J + 4 * B * (C * B + C * A + A * B) * C


def at_pair(edge):
    u, v = B, C
    U, V = (I - A) * u, (I - A) * v
    y, r, z, w = I, J, C * B, B * C

    def at(X):
        return directed(X, edge)

    for x, rev in ((y, y), (w, w), (r, r), (U, U), (V, w - z), (z, w - V)):
        assert at(x.star().swap("a", "b")) == at(rev)
    assert at(T) == at(y + 4 * w - 9 * r - 4 * U - 4 * V + 4 * z)
    assert at(S * (I - u - v)) == at((-1) * w + 3 * r + 2 * U + 2 * V - 2 * z)
    assert at(S * u) == at(y - 3 * r - 2 * U + 2 * z)
    assert at(S * v) == at(3 * w - 3 * r - 2 * V)
    # Negative controls for a sign and a coefficient error.
    assert at(z.star().swap("a", "b")) != at(w + V)
    assert at(T) != at(y + 4 * w - 9 * r - 4 * U - 4 * V + 3 * z)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    at_root()
    at_pair(True)
    at_pair(False)
    print("Projection algebra, directed reversal, both support cases and negative controls passed.")
