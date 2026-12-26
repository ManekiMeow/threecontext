"""Exact small inequalities from exclusions/16-subcubic.md. Requires SymPy."""
from itertools import product

from sympy import Matrix, Rational as R, eye, ones, zeros


def check_stochastic():
    def values(gamma):
        return [1 / (10 * (1 + gamma)) + (1 + R(k, 10))**2 / (k - (1 + gamma)*k*k/10)
                for k in range(1, 6)]

    assert min(values(R(1, 2))) == R(12, 11)
    a1, a2, a3, a4, a5 = values(R(1, 3))
    assert a2 == min(a1, a2, a4, a5)
    assert (a3 + 2*a2)/3 == R(2477, 2376) > R(25, 24)
    assert a2 + R(4, 9)*(a3-a2) + R(1, 96)*(a1-a2) > R(25, 24)
    for x in range(1, 11):
        z = max(3*x, 7*x-13, 23 if x == 5 else 0)
        for y in range(max(x, 11-x), 11):
            assert z - x*(10-y) + int(x == y == 6) >= 3*(x+y-10)
    print("Stochastic thresholds and flow cut bounds verified")


def moment_bound(alpha, z, e):
    """Bound the sum of the nine largest row scores using three local counts."""
    size_w, r = 5 + alpha, e + 2*alpha - z
    c = Matrix([[113, 97, 16], [97, -22, 0], [16, 0, 0]]) / 256
    gram = Matrix([[10, 1, 2], [1, 1, alpha], [2, alpha, 2]])
    k = Matrix([[35, 6+alpha, 8+3*alpha], [6+alpha, 1, 2-z], [8+3*alpha, 2-z, alpha]])
    a = 39*c - 6*c*gram*c + c*gram*c*gram*c - c*k*c
    b = 12*c - 2*c*gram*c
    # In tr(C U^T G^2 U) entries (2,3), (3,2) and (3,3) have coefficient zero.
    gram2 = Matrix([[131+6*alpha, 23+3*alpha-z, 30+10*alpha-3*z],
                    [23+3*alpha-z, 6+alpha, 0], [30+10*alpha-3*z, 0, 0]])
    # Omit -6t from the trace and -2t from the row bound, as in the proof.
    trace = (1540 - 39 - 210 - (1+3*size_w+6*r)
             + (a*gram + b*k + 3*c*gram2).trace() - 108*(15-R(1, 8)))

    def row(x, h, gx, gh, ggx, ggh, cube):
        d = 3 + 3*x + h
        u = Matrix([1, x, h])
        v = Matrix([d, gx, gh])
        w = Matrix([3*d+3*gx+gh, ggx, ggh])
        extra = (u.T*a*u + v.T*b*u + 2*w.T*c*u + v.T*c*v)[0]
        return 154 - 39*x - 6*d - cube + extra - 108*(R(3, 2)-R(1, 8)*x)

    lower = [row(1, alpha, 1, 2-z, 6+alpha, 2-z+size_w*alpha+4*z-2*e,
                 1+2*size_w+2*r)]
    for in_v, h in product([0, 1], repeat=2):
        if h and not (z if in_v else 2-alpha-z):
            continue
        d = 2 + in_v + h
        endpoints = [0, min(2, e)] if in_v else [max(0, d-r), d]
        for m, n in product(endpoints, [0, 2-alpha-h]):
            lower.append(row(0, h, 1-in_v, alpha*(1-in_v)+n, 1-in_v+d-m,
                             (1-in_v)*(2-z) + (d-m)*alpha + d*h,
                             (1 + 2*min(d, r))*(1-in_v)))
    return trace - min(lower)


def check_boundary():
    cols = [(0, 3), (0, 1, 2), (1, 3, 4), (2, 3, 5), (1, 6, 7),
            (2, 8, 9), (4, 6, 8), (4, 7, 9), (5, 6, 9), (5, 7, 8)]
    h = zeros(10)
    for j, col in enumerate(cols):
        for i in col:
            h[i, j] = 1
    sign = ones(10) - 2*h
    total = 0
    for s in (sign, sign.T):
        diagonal = (s*s.T/4 + 2*eye(10)).inv().diagonal()
        total += sum(diagonal) - max(diagonal)
    assert total == R(172141, 38049) > R(9, 2)
    print("Boundary pair inverse score", total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    check_stochastic()
    for alpha, z, bound in [(0, 0, -3), (0, 1, -4), (0, 2, -R(9, 10)), (1, 1, -R(17, 10))]:
        start = 1 if alpha or z == 0 else 2
        upper = max(moment_bound(alpha, z, e) for e in range(start, 5-2*alpha))
        assert upper < bound
        print(f"alpha={alpha}, z={z}, maximum {upper} < {bound}")
    check_boundary()
