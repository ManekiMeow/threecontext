"""Fixed identities and strict constants from the five short bases notes.

These checks concern the algebra and a single symbolic angular word.
The classification and implication arguments are in the linked proofs.
"""

from math import factorial

import sympy as sp


R = sp.Rational
PI_LO, PI_HI = R(333, 106), R(355, 113)


def cos_bound(x, upper):
    """Alternating Taylor bound at a nonnegative rational below pi/2."""
    assert 0 <= x < PI_LO / 2
    return sum((-1)**i * x**(2*i) / factorial(2*i)
               for i in range(7 if upper else 6))


def check_word():
    # Sections 82, 84 and 89. Construct angles from the consecutive slots.
    a, b, delta = (sp.symbols(f"{s}:5") for s in ("a", "b", "delta"))
    d = [a[i]+b[i] for i in range(5)]
    turn = sum(d)+sum(delta)  # one quarter turn
    theta = [0]
    for steps in zip(a, b, delta):
        for step in steps:
            theta.append(theta[-1]+turn+step)
    assert sp.expand(theta[-1]-16*turn) == 0
    for i in range(5):
        window = [(4*(3*i+1)+k) % 15 for k in range(6, 10)]
        assert window == [4*s % 15 for s in
                          (3*(i-2)+1, 3*(i-1)+2, 3*(i+1), 3*(i+2)+1)]
    sigma = sp.Symbol("sigma")
    beta = b[4]+delta[4]+d[0]+sigma
    gamma = delta[0]-sigma+d[1]+delta[1]+d[2]+delta[2]+a[3]
    alpha = delta[0]-sigma+d[1]+delta[1]+a[2]
    positions = [-turn-b[0]-sigma, 2*turn+delta[0]-sigma+a[1],
                 turn+alpha, gamma, -beta]
    for i, (angle, wraps) in enumerate(zip(positions, (0, 0, 1, 2, 3))):
        assert sp.expand(theta[3*i+1]-theta[2]-sigma-angle-4*wraps*turn) == 0


def check_comparisons():
    # Sections 80 and 81.
    assert 8*R(8, 5)/(1+R(8, 5))**3 > R(5, 6)**2
    for ratio, cap in ((R(5, 6), R(8, 5)), (R(3, 5), R(3, 2))):
        assert (1+ratio)**2 > cap**2*(1+ratio**2*(cap-1)/(cap+1))
    u, z, A, v = sp.symbols("u z A v")
    square = (u+z)**2-4*u*(1+A*u)*z*(1-A*z)
    assert sp.expand(square-(u-(1+2*A*u)*z)**2) == 0
    assert R(3, 2)*(1+1/(9*(R(3, 2)**2-1)))**2 > R(4, 3)**2
    diff = (1+v)*(2+v+9*v/25)**2-(1+3*v/5)**2*(2+v)**2
    assert sp.expand(625*diff-v*(400+31*v-494*v**2-225*v**3)) == 0

    # Sections 86, 87 and 90.
    a, b, s, w = sp.symbols("a b s w")
    sin, cos = sp.sin, sp.cos
    assert sp.trigsimp(sin(a+b)*cos(s-a)-cos(s)*sin(b)-cos(a+b-s)*sin(a)) == 0
    poly = 8*(w-1)*(4*w-1)-w*(2*w+1)**2
    assert sp.expand(16*poly.subs(w, z+R(7, 4))-9-324*z-112*z**2+64*z**3) == 0
    assert sp.trigsimp(sin(a+b+s)*cos(a)-cos(b)*sin(s)-sin(a+b)*cos(s+a)) == 0
    assert cos_bound(PI_HI/5, False) > R(4, 5)
    assert cos_bound(3*PI_HI/10, False) > R(5, 9)
    assert cos_bound(2*PI_LO/5, True)**2 < R(4, 5)**2/5


def check_winding_constants():
    # Section 91.
    xi = R(27, 64)
    assert cos_bound(R(9, 8), False) > xi
    assert cos_bound(R(9, 20), True)**5*R(19, 18)**2 < R(37, 54)
    assert cos_bound(R(3, 8), True)**6 < R(37, 54)
    assert cos_bound(3*PI_LO/10, True)*cos_bound(7*PI_LO/60, True)**6 < xi
    h = R(49, 100)
    assert xi*h < R(23, 50)**2
    assert (1-h*xi)/(h+xi+2*h*xi) > R(59, 100)
    assert R(73, 100)**2*(1+R(8, 7))/2 < R(59, 100)

    # Section 92.
    assert cos_bound(3*PI_LO/28, True)**14 < R(1, 2)
    assert cos_bound(PI_HI/7, False)**2 > R(4, 5)  # 2 tan(pi/7) < 1
    a, b = R(483, 1000), R(532, 1000)
    assert cos_bound(PI_LO/7, True)**7 < a
    assert cos_bound(PI_LO/8, True)**8 < b
    assert 1-a*a > R(9, 5)**2*a*a
    z = sp.Symbol("z")
    diff = ((1-z/2)**2 - 2*a**2*(1+z/2)**2*(1-9*z/5)**2
            - b*(1+z*z)*(1-z*z/4))
    lower = (14+2130*z-980*z**2-10920*z**3-2450*z**4)/10000
    assert all(k >= 0 for k in sp.Poly(diff-lower, z).all_coeffs())
    assert 2130*27 > 980*9+10920*3+2450


def check_two_pairs():
    # Sections 94 and 96.
    c, w, z = sp.symbols("c w z")
    assert cos_bound(R(6, 5), False) > R(1, 3)
    assert R(9, 8)*cos_bound(R(2, 5), True)**6 < R(7, 9)
    assert sp.factor((1+c)**3-8*c) == (c-1)*(c**2+4*c-1)
    assert (c**2+4*c-1).subs(c, R(1, 3)) > 0

    # Section 97.
    assert cos_bound(PI_LO/5, True)**5 < R(7, 20)
    p = R(17, 40)
    assert 4*p**2/(1+p)**2 > R(7, 20)
    assert 1-p**2 > R(9, 10)**2 and cos_bound(R(9, 8), False) > p
    assert R(19, 18)*cos_bound(R(9, 20), True)**5 < 1-2*p**2
    assert R(27, 64)*R(9, 16) < R(1, 4)
    assert cos_bound(2*PI_LO/15, True)**5/2 < R(7, 20)

    # Section 98. Certify the log-convex bounds at their endpoints.
    p, q = R(13, 25), R(543, 500)
    assert R(5, 4)**3 < R(64, 27)
    assert R(19, 13)**2*q < R(64, 27)
    assert (1+p)*q**2/2 < 1
    assert cos_bound(1, False) > p and q*cos_bound(R(1, 3), True)**3 < 1
    assert R(7, 4)**2*q < 4 and R(7, 10)**2*q < 1-2*R(2, 5)**2
    for endpoint, bound in ((R(1, 3), R(33, 32)), (p, q)):
        assert (2*bound-1)**2*(1-endpoint**2) > 1
        assert (1+endpoint)**3*bound**2 < 8*endpoint

    # Section 99. Work with rational functions of the secant w.
    lo, hi = R(33, 20), R(12, 5)
    t, g = (w+1)/2, (2+1/w)/3
    assert (t*w*g).subs(w, lo) < R(64, 27)
    assert sp.cancel(18*w**2*(t*g**2-1)-(w-1)*(4*w**2-6*w-1)) == 0
    assert 4*lo**2-6*lo-1 < 0
    for endpoint in (lo, 3):
        assert (4*(w**2-1)-t**2*(1+t*w)).subs(w, endpoint) > 0
    assert (1-2/w**2-g**2).subs(w, hi) == R(5, 1296)
    k = R(21, 10)
    assert hi**2 > (k-1)**2*(hi**2-1)
    poly = 4*k*(w-1)*(2*w+1+k*(w-1))-w*(2*w+1)**2
    shifted = 1056+57755*z+26600*z**2-10000*z**3
    assert sp.expand(2500*poly.subs(w, z+lo)-shifted) == 0
    assert 26600 > 10000*(hi-lo)

    # Sections 100 and 101.
    assert sp.cancel(6*w**2*(1-2/w**2-t*g/w)-(4*w**2-3*w-13)) == 0
    assert (4*w**2-3*w-13).subs(w, R(9, 4)) > 0
    assert (t*w*g).subs(w, R(9, 4)) == R(143, 48)
    V = (2*w+1)/12
    assert (w-1-V).subs(w, lo) > 0
    cert = 432*w**2*((w**2-1)*(1-(1+V)*g**2)+V**2)
    rhs = 3*(3-7*z)**2+z**3*(324+44*z-32*z**2)
    assert sp.cancel(cert.subs(w, z+1)-rhs) == 0
    assert 324 > 32*2**2
    assert (sp.sqrt(65)-4)/(9*sp.sqrt(2)) < R(48, 143)
    assert R(2, 3)-R(2, 3)**3/6 > 1/lo
    assert R(2, 3)**2/(16*cos_bound(R(2, 3), False)) < R(1, 28)
    assert (t*w*g).subs(w, 3) == R(14, 3) and R(1, 28) < R(9, 196)
    p = R(79, 100)
    assert 1-1/lo**2 > p**2 and 2*p**3*(1+p) > 1


if __name__ == "__main__":
    check_word()
    check_comparisons()
    check_winding_constants()
    check_two_pairs()
    print("Verified the short-basis word, angle identities and winding bounds.")
