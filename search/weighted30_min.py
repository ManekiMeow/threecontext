"""Verify the finite rational inequalities of Theorem 3.94a and Propositions 3.116a,b."""
from fractions import Fraction as Q

EPS = Q("0.07")
BETA = Q("0.018")
GAMMA = Q("0.14")
FIRST = Q(13, 50), Q(5, 6), Q(47, 6)
SECOND = Q(3, 10), Q(3, 4), Q(8)


def compression_and_sectors():
    assert EPS / (4*(1-EPS)) <= GAMMA**2
    assert (Q(2, 3)-GAMMA)/(2+9*GAMMA+EPS) >= Q(1, 9)
    assert Q(2, 3)/(2+EPS) >= Q("0.3") and 2 > 9*GAMMA
    assert Q("2.8")**2/(4*Q("1.7")) - Q("0.3") <= Q("0.9")
    assert EPS/4 <= BETA <= GAMMA**2
    assert 4*(Q(3, 4)-BETA)*(1-2*GAMMA)**2 > (1+4*BETA)**2
    assert 2-8*BETA >= Q("1.85")
    assert Q(1, 2)+(18-81/Q("1.85"))*BETA > 0
    assert EPS/3 + Q("0.45")*EPS**2 < Q(1, 16)
    assert Q(2, 3)+GAMMA < Q("0.81")


def degree_bound(params, c, m, n=10):
    """Check all affine minorants, return H(c). Use n=10 in the two-side case."""
    mu, w, h = params

    def f(k):
        b = h / (3 + mu*k)
        return k*b*(b-2*w)

    slope = f(3)-f(4)
    linear = 9+6*mu+9*mu**2+2*w*(3+9*mu)-4*h
    assert linear < 0 < slope
    for k in range(10):
        xi = (f(3)-f(k))/slope-(k-3)
        assert xi >= 0
        q = Q(4, n)+m*(k-3)-xi/10
        if k <= 1:
            assert q <= Q(k-1, 9)+Q(18, n*n)
        else:
            assert q <= 0 or q*q <= Q(8*(k-1), n*n)
    return (9*w**2+(1-c)*linear+2*f(3))/slope


def two_sides(total, denominator, target, chain=False):
    c = Q(1, denominator)
    eps = 9*c
    assert eps <= (Q(".075") if chain else EPS)
    m = Q("0.089")
    if total == 23:
        params, r, s = SECOND, Q("0.05"), Q("0.06")
    else:
        params, r, s = FIRST, Q("0.23"), Q("0.24")
    H = degree_bound(params, c, m)
    at = Q(1, 2)-Q(8, total)+5*r/18+2*s/total
    ag = Q(2, 3)-m-at
    ac = Q(7, 4)+(12-3*s)/total
    assert at > 0 and ag > Q(1, 10) and ac > 0
    rhs = (at*(Q("0.65") if chain else Q("0.64"))*eps + ag*H + ac*c + 9*c**2/8
           + (Q(7, 16)+Q(1, 3))*eps + Q("0.45")*eps**2 + 5*r**2/36+s**2/total)
    lhs = Q(16, total)-Q(1, 5)-Q(total, 50)
    if chain:
        lhs += Q(1, 50)
    assert rhs < Q(target) < lhs
    print(f"N={total}, c={c}: RHS {rhs} < {target} < {lhs}")
    return ag


def one_side(n, denominator):
    c = Q(1, denominator)
    eps = 9*c
    assert eps <= EPS
    m = Q(2, 25)
    H = degree_bound(SECOND, c, m, n)
    a = Q(1, 4)-Q(2, n)
    b = Q(2, 3)-m-2*a
    assert a > 0 and b > Q(1, 5)
    rational = (2*a*eps + b*H/2 + (Q(13, 8)+Q(3, n))*c
                + 9*c**2/16 + (Q(7, 16)+Q(1, 3))*eps + Q("0.45")*eps**2)
    lhs = Q(6, n)-Q(1, 2)
    gap = lhs-rational
    assert gap > 0 and gap**2 > (b*Q("1.35"))**2*eps
    print(f"n={n}, c={c}: RHS < {lhs} after squaring")


def single_neighbour():
    """Endpoint and retained-slack inequalities of Propositions 3.116a,b."""
    assert Q(3, 44)*Q(4, 9) > 1-Q(225, 231)
    for F, expected in [(Q(2, 9), Q(1263, 1232)), (Q(4, 9)-Q(1, 126), Q(44268, 42955))]:
        assert Q(3, 44)+Q(7, 66)*(Q(13, 14)**2/F+4/(1-F)) == expected > 1

    c, eps_max, g = Q(1, 121), Q(".075"), Q(".15")
    beta = eps_max/4
    assert 9*c <= eps_max and beta <= Q(".14")**2
    assert eps_max/(4*(1-eps_max)) <= g*g
    assert (Q(2, 3)-g)/(2+9*g+eps_max) >= Q(1, 9)
    assert Q(2, 3)/(2+eps_max) >= Q(".3") and 2 > 9*g
    assert 4*(Q(3, 4)-beta)*(1-2*Q(".14"))**2 > (1+4*beta)**2
    assert 2-8*beta >= Q("1.85") and Q(".5")+(18-81/Q("1.85"))*beta > 0
    threshold = Q(1, 40)
    assert 3300*threshold**2 - 121*threshold + 1 > 0 and 6600*threshold > 121
    ag = two_sides(20, 121, "0.215", chain=True)
    mu, w, h = FIRST

    def f(k):
        b = h/(3+mu*k)
        return k*b*(b-2*w)

    for k in range(1, 10):
        xi = (f(3)-f(k))/(f(3)-f(4))-(k-3)
        coeff = ag*xi - Q(2, 5)-Q(".089")*(k-3)
        assert coeff >= (0 if k <= 2 else -Q(".49"))
    assert (2+eps_max)*threshold + 3*c < Q(".077")
    assert ((4-Q(".24"))/20-Q(".077"))**2 > Q(".49")*threshold
    print("Single-neighbour degree bounds and chain exclusion verified.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    compression_and_sectors()
    two_sides(20, 132, "0.1992")
    two_sides(21, 200, "0.1403")
    two_sides(22, 400, "0.0858")
    two_sides(23, 1050, "0.0350")
    one_side(10, 800)
    one_side(11, 3000)
    single_neighbour()
