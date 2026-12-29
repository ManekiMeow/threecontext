"""Small rational checks for AUDIT_HIGH_CONTACTS.md. Standard library only."""
from fractions import Fraction as Q
from math import comb, prod


def partitions(n, top):
    if n == 0:
        yield ()
    for k in range(min(n, top), 0, -1):
        for rest in partitions(n - k, k):
            yield (k,) + rest


def determinant(parts):
    t = sum(Q(m, 8 + 4 * m) for m in parts)
    return (1 - t) * 8 ** (sum(parts) - len(parts)) * prod(8 + 4 * m for m in parts)


def ceiling():
    # The duplication lemma for unrestricted positive definite Grams.
    best = {0: 1, 1: 11}
    for n in (*range(2, 10), 11):
        best[n] = max(determinant(p) for p in partitions(n, n))
        assert best[n] > 64 * best[n - 2]
    assert best[11] < (339 * 1024) ** 2
    print("order 11 maximum over blocks, divided by 1024 squared:", best[11] / 1024**2)


def root_test():
    for k, lam, lo, hi in [(1, Q(".16"), Q(10, 9), Q(10, 9)),
                           (2, Q(".16"), Q(20, 9), Q(20, 9)),
                           (3, Q(".16"), Q(10, 3), Q(10, 3)),
                           (4, Q(".043"), Q("4.36"), Q("4.37")),
                           (5, 0, Q("4.47"), Q("4.48")),
                           (6, 0, Q(50, 9), Q(50, 9))]:
        a, b = Q(10 * (k - 1), 9), Q(10 * k, 9)

        def K(t):
            v = t - Q("4.6")
            return Q(".026") * v**2 + Q(".08") * v + Q(".125") + Q(".075") * k + lam

        def J(t):
            return Q(".052") * (t - Q("4.6")) + Q(".08") - Q(".15") * K(t)

        assert a <= lo <= hi <= b
        assert lo == a or J(lo) <= 0
        assert hi == b or J(hi) >= 0
        assert lo == hi or Q(".052") * (lo - Q("4.6")) + Q(".08") >= 0
        x = 2 * K(lo)
        assert x > 0
        log_floor = (x - 1 / x) / 2 if x < 1 else 2 * (x - 1) / (x + 1)
        value = (1 + log_floor) / 2 - Q(".125") - Q(".075") * hi
        value -= Q(".08") * (k - Q("4.8")) + Q(10, 9) * lam
        assert value > Q(".011")
        print("degree", k, "root bound in millionths >", int(10**6 * value))


def multiply(X, Y):
    Z = [0] * (len(X) + len(Y) - 1)
    for i, x in enumerate(X):
        for j, y in enumerate(Y):
            Z[i + j] += x * y
    return Z


def endpoints():
    c = Q(10**10, 18 * 9**8)
    l, r, u = Q(4, 9), Q(".471"), Q(".131")
    assert -10 * l**2 + 7 * l - 1 < 8 * u**2
    assert -10 * r**2 + 7 * r - 1 < 8 * Q(".1")**2
    assert c * (3 - 7 * r + 8 * (r + Q(".1"))**2 - Q("1.6")) * (1 + r + Q(".1"))**8 > 340
    assert 3 - 7 * l + 8 * (l + u)**2 - 16 * u > Q(".44")
    for m in (l, r):
        # Put h=u*t.  The exponent is A+B*t^2.
        a = m - Q(".46")
        A = Q(".22") - 16 * a - 26 * ((-10 * m**2 + 7 * m - 1) / 9 + 2 * a**2)
        B = Q(208, 9) * u**2
        q = [3 - 7 * m + 8 * m**2, 16 * (m - 1) * u, 8 * u**2]
        power = [comb(8, i) * (1 + m)**(8 - i) * u**i for i in range(9)]
        exp = [1 + A + A**2 / 2 + A**3 / 6, 0, B * (1 + A + A**2 / 2),
               0, B**2 * (1 + A) / 2, 0, B**3 / 6]
        P = multiply(q, multiply(power, exp))
        assert len(P) == 17
        beta = [c * sum(P[i] * Q(comb(j, i), comb(16, i)) for i in range(j + 1))
                for j in range(17)]
        assert min(beta) > (Q("342.676") if m == l else Q("344.837"))
        print("M =", m, "least Bernstein coefficient in thousandths >", int(min(beta) * 1000))


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    ceiling()
    root_test()
    endpoints()
