"""Check the residual identities of Theorem 3.48s by exact symbolic multiplication."""

import sympy as m

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

q = m.Rational
r = m.sqrt
A = m.Matrix([[q(1, 2), 0], [0, 1], [0, 0], [r(3) / 2, 0]])
b = m.Matrix([[r(q(5, 8)), 0], [-r(q(3, 8)), 0], [0, r(q(7, 8))], [0, -r(q(1, 8))]])
c = m.diag(1, -1, 1, -1) * b
B, C = b * b.T, c * c.T
E = A * A.T + B + C - q(3, 2) * m.eye(4)
M = A.T * B * A
N = A.T * C * A
J = A.T * E * A
H = 4 * A.T * E**2 * A
L = M - N


def sym(U):
    return (U + U.T) / 2


def check(U):
    V = m.simplify(U)
    assert V == m.zeros(2), V


I = m.eye(2)
P = A.T * (B * C - C * B) * A
assert P[0, 1] != 0
print(H, J, L, P)
check(64 * M**2 - 4 * I - 30 * J - 20 * L - 5 * H)
check(32 * A.T * B * C * B * A - 2 * I + 5 * J - L)
check(8 * sym(H * M) - 2 * H - J - 2 * L)
check(32 * 4 * A.T * B * E**2 * B * A - 3 * H - 24 * J - 6 * L)
check(512 * 4 * A.T * B * C * E**2 * C * B * A - 27 * H - 18 * L)
check(64 * sym(M * N) - 4 * I - 10 * J + 5 * H)
check(128 * sym(A.T * B * C * B * C * A) + 4 * I + H - 14 * J)
check(4 * H**2 - 3 * H + 2 * J)
a, b, c, d = m.symbols("a b c d", real=True)
x = m.Matrix([a, b])
y = m.Matrix([c, d])
assert (
    m.expand(
        4 * (x.T * L * y)[0] ** 2
        + 5 * (x.T * (H - 2 * J) * y)[0] ** 2
        - 5 * (x.T * H * x)[0] * (y.T * H * y)[0]
    )
    == 0
)
print("all endpoint operators checked")
