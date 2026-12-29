"""Check the scalar certificate of note 134 and its appended linear inequality."""

from fractions import Fraction as F

import fifth_pair
from check_four_values import bernstein, certify
from model import System


def check():
    assert F(71, 100)**2 > F(1, 2)
    assert (F(9, 4)-1) * F(71, 100) < 1

    def spread(w, a, b):
        return (1 + w - 2*a*w) * (F(1, 4) - w*w/2) + (1 + w)*b

    for w in map(F, range(4)):
        assert spread(w, F(9, 4), F(1, 16)) == (w-F(1, 2))**2 * (7*w+5)/4
    certify(lambda w: spread(w, F(3, 2), F(1, 100)), 3, F(0), F(71, 100))
    assert F(7, 5) * F(71, 100) < 1

    steps = [
        (0, 340, 9, F(625, 687)),
        (340, 450, 10, F(371, 871)),
        (450, 503, 11, F(296, 339)),
        (503, 690, 11, F(1664, 3051)),
        (690, 750, 8, F(1)),
    ]
    last = 0
    for i, (start, stop, n, weight) in enumerate(steps):
        assert start == last < stop and 0 <= weight <= 1
        last = stop

        def bound(z, y, b):
            T = F(1, 2) + y
            M = T*3/4 if i == 0 else T - z*z
            J = [
                -F(9, 4)*y-F(1, 16),
                -F(3, 2)*y-F(1, 100),
                -F(6, 5)*y,
                z*z-F(1, 4)-y,
            ][min(i, 3)]
            assert b >= F(1, 4)
            return (
                (3*b*b-b)*(z**3-3*y/2) - b*b*(2*b-F(1, 2))*M
                - z**5 - z**4/2 + 5*y/4 + 5*J/12 + F(8, 125)
            )

        def polynomial(z):
            def mix(y):
                return weight*bound(z, y, F(n, 20)) + (1-weight)*bound(z, y, F(n+1, 20))

            # The coefficient of y does not depend on z.
            if i == 4:
                assert mix(F(1)) > mix(F(0))
                return mix(4*z*z/3-F(1, 2))
            assert mix(F(1)) == mix(F(0))
            return mix(F(0))

        coeff = bernstein(polynomial, 5, F(start, 1000), F(stop, 1000))
        assert min(coeff) > F(1, 5000)
        print("interval", i+1, "minimum Bernstein coefficient", min(coeff))
    assert last == 750
    def net(e, p):
        return 3*e/16 + F(45, 64)*p/12 - F(45, 128) - F(35, 64)*F(11, 112) + F(8, 125)

    assert net(F(2), F(0)) > 0 and net(F(7, 10), F(7, 10)*F(23, 10)**2) > 0
    for j in range(6):
        b, a = F(3, 2), F(j)
        f = lambda n: b**n - a**n
        assert f(5) + f(4)/2 - 5*f(3)/6 == (b-a)*(
            F(39, 8) + F(13, 4)*a + F(13, 6)*a**2 + 2*a**3 + a**4
        )


def rows():
    for dim in [True, False]:
        s = System()
        fifth_pair.apply(s, dim=dim)
        assert len(s.pos) == 1
        for key, i in s.ids.items():
            def value(*args):
                return F(i == s.ids.get(args))

            unit = F(i == 0)
            D, C, Q = [32*value("four", "sum", name) for name in "DCQ"]
            X = 32*value("four", "fifth")
            m = 10*value("four", "principal", "mu", 1)
            e = 54*value("four", "frame", "u", 2, 1)
            h = unit/4 - ((Q-6*unit)/6 - m + 9*unit/4)
            u = D + 2*C - 81*unit/4 + 2*(Q-39*unit/2)
            v = 10*X - 5*(D+2*C+Q)/2 + 1215*unit/16
            target = v-u/2 + 5*(Q-20*unit)/4 + 5*h/12 + 8*unit/125 - 9*e/4
            assert s.pos[0].get(i, 0) == 18000*target, key
        assert (("four", "frame", "u", 2, 1) in s.ids) != dim


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    check()
    rows()
