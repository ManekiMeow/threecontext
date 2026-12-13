"""Fixed algebraic checks for the prescribed-pair and repeated-ray arguments."""

import sympy as sp


R = sp.Rational


def check_projection():
    # Sections 108 through 110. No numerical tolerances.
    X, r = sp.symbols("X r")
    minor = (X-r**2)*(1-X)/(X*(1-r**2))
    assert sp.cancel((1-r)/(1+r)-minor-(X-r)**2/(X*(1-r**2))) == 0
    assert R(3, 5) > R(10, 13)**2
    assert sp.sqrt(R(3, 23)) < R(4, 11)
    assert 1/sp.sqrt(3)-R(8, 33) > R(1, 3)
    assert R(3, 7) > R(27, 64)
    u = R(7, 27)
    assert (1-2*u)/(1+2*u) == R(13, 41) > R(1, 4)
    assert R(1, 3)+sp.sqrt(R(5, 162)) < sp.sqrt(R(5, 18))


def check_blocks():
    # Section 112. One telescoping identity, up to cyclic relabelling.
    a = sp.symbols("a:15")
    turn = sp.Symbol("turn")
    assert sp.expand(sum(a[(i+4) % 15]-a[i]-turn for i in (3, 7, 11))
                     + 4*turn-(turn-a[3]+a[0])) == 0

    # Section 114. Use a vertical coordinate of one on both third rays.
    X, Z, S, C = sp.symbols("X Z S C", positive=True)
    P = sp.Matrix([1, 0, X])
    T = S/C
    for Q, k, w in ((sp.Matrix([-C, -S, C/X]), 1/T, Z/X),
                    (sp.Matrix([-S, C, S/X]), -T, X/Z)):
        third = sp.Matrix([-X, k*(X+1/X), 1])
        following = sp.Matrix([-k*(Z+1/Z), -Z, 1])
        assert all(sp.cancel(v.dot(q)) == 0 for v, q in
                   ((P, Q), (P, third), (Q, third)))
        assert sp.cancel(third.dot(following)-1+abs(k)*(w-1/w)) == 0
    phi = (1+sp.sqrt(5))/2
    assert sp.expand(phi**2-phi-1) == 0


if __name__ == "__main__":
    check_projection()
    check_blocks()
    print("Verified the projection minor, probability bounds and two-block identities.")
