"""Exact seed checks for cycle_cancellation.md. Run with assertions enabled."""

from itertools import product

from sympy import I, Matrix, Rational, eye, expand, pi, symbols, zeros


def check_seed():
    # Coordinates are (k, i), with i a two-bit integer.
    a_basis = zeros(8)
    c_basis = zeros(8)
    for k, u, i in product(range(2), range(4), range(4)):
        sign = (-1) ** ((u & i).bit_count())
        a_basis[4 * k + i, 4 * k + u] = Rational(sign, 2)
    col = 0
    for h, direction in enumerate((2, 1)):
        for i in range(4):
            j = i ^ direction
            if j < i:
                continue
            for sign in (1, -1):
                for k in range(2):
                    value = Rational((-1) ** (h * k), 2)
                    c_basis[4 * k + i, col] = value
                    c_basis[4 * k + j, col] = value * sign
                col += 1
    assert col == 8
    for basis in (a_basis, c_basis):
        assert basis.H * basis == eye(8)
        assert all(sum(x != 0 for x in basis[:, j]) == 4 for j in range(8))
    ac = a_basis.H * c_basis
    assert all(abs(entry) < 1 for entry in ac)

    gamma = symbols("gamma", real=True)
    total = 0
    for b in range(8):
        k, i = divmod(b, 4)
        t = eye(8)
        t[b, b] = 0
        for h, direction in enumerate((2, 1)):
            j = i ^ direction
            x, other = 4 * k + j, 4 * (1 - k) + j
            s = (-1) ** h
            block = Matrix([[1, s * (-1 - 2 * I * gamma)],
                            [s * (-1 + 2 * I * gamma), 6]])
            assert block.H == block
            assert expand(block.det()) == 5 - 4 * gamma**2
            t[x, other] = block[0, 1]
            t[other, x] = block[1, 0]
            t[other, other] = block[1, 1]
        assert t.trace() == 17 and t[:, b] == zeros(8, 1)
        a_neighbours = [a for a in range(8) if a_basis[b, a]]
        c_neighbours = [c for c in range(8) if c_basis[b, c]]
        assert len(a_neighbours) == len(c_neighbours) == 4
        pairs = [(a, c) for a, c in product(a_neighbours, c_neighbours) if ac[a, c]]
        assert all(sum(a == i for a, _ in pairs) == 2 for i in a_neighbours)
        assert all(sum(c == j for _, c in pairs) == 2 for j in c_neighbours)
        for a, c in pairs:
            ca = ac[a, c].conjugate()
            assert 2 * c_basis[b, c].conjugate() * a_basis[b, a] == ca
            cta = (c_basis[:, c].H * t * a_basis[:, a])[0]
            assert expand(cta - I * gamma * ca) == 0
            assert expand(ca - cta / 136 - (1 - I * gamma / 136) * ca) == 0
        total += len(pairs)
    assert total == 64
    print("Three orthonormal bases in dimension 8, 64 contacting triples.")
    print("Every block and triple identity holds symbolically in gamma.")


def check_angle():
    n = 256
    angle = pi / 512
    assert n * angle == pi / 2
    # tan(t) <= 2t/sqrt(3) on [0, pi/6], and pi < 22/7.
    assert 136**2 * (2 * 22)**2 < 3 * (512 * 7)**2
    print("The phase choice lies in range and the two powers cancel.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so the exact checks execute.")
    check_seed()
    check_angle()
