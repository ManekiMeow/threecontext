"""Exact identities and a fixed 26-ray example for sections 25–45.

Run with python3 ks3d/check_five_survivors.py. The general exclusions are
proofs in the notes. There is no search over incidence patterns here.
"""

from itertools import combinations

import sympy as sp


def check_split():
    # Section 26. Squared heights with the unit-sum constraint eliminated.
    s, t = sp.symbols("s t", positive=True)
    low = (1-s*t)/(s+t+2*s*t)
    difference = s*t*(1-s*low) - low
    assert sp.cancel(difference*(s+t+2*s*t) - (s*t**2*(1+s)**2+s*t-1)) == 0

    # Section 28. The two equality cases for the chain products.
    for t in ((sp.sqrt(5)-1)/2, sp.sqrt(2)-1):
        third = (1-t)/(2*t)
        assert 0 < third < 1 and t < 1/sp.sqrt(2)
        assert sp.simplify(2*t/(1+t) + third/(1+third) - 1) == 0
        if t > sp.Rational(1, 2):
            assert sp.simplify(third - (1+t)*t**2/2) == 0
        else:
            assert sp.simplify(third - (1+t)/2) == 0
            assert sp.simplify(t - (1-t**2)/2) == 0

    # Section 30. The hypothetical last ray and the two forced contacts.
    S, r = sp.symbols("S r", positive=True)
    T = 1/(S*(1+r**2))
    K = 1-S*T
    w = S*r
    z = K*w/(1+S**2)
    u = K*z/(1+T**2)
    s, t = sp.Matrix([1, 0, S]), sp.Matrix([-1, 0, T])
    v, y = sp.Matrix([-S, w, 1]), sp.Matrix([T, -T*r, 1])
    a = sp.Matrix([-S, -(1+S**2)/w, 1])
    b, bp = sp.Matrix([-S, u, 1]), sp.Matrix([-S, -(1+S**2)/u, 1])
    c, cp = sp.Matrix([T, z, 1]), sp.Matrix([T, -(1+T**2)/z, 1])
    for basis in ((s, v, a), (s, b, bp), (t, c, cp)):
        assert all(sp.cancel(p.dot(q)) == 0 for p, q in combinations(basis, 2))
    for p, q in ((v, y), (t, y), (a, c), (b, cp)):
        assert sp.cancel(p.dot(q)) == 0
    assert sp.cancel(z*r/T - S**2*r**4/(1+S**2)) == 0


def check_gap_relations():
    # Recover each height squared from its own three cyclic gaps in section 35.
    X = sp.symbols("X:5", positive=True)
    Y = sp.symbols("Y:5", positive=True)
    gaps = [g for i in range(5) for g in (X[i], Y[i], Y[i])]
    squares = [g*gaps[(j+10) % 15]/gaps[(j+5) % 15] for j, g in enumerate(gaps)]
    W = [X[i]*Y[(i+2) % 5]/(Y[i-1]*Y[i]) for i in range(5)]
    left, middle, right = (squares[j::3] for j in range(3))
    K2 = [l*r for l, r in zip(left, right)]
    T = sp.symbols("T:5", positive=True)
    assert sp.cancel(sp.prod(K2) - sp.prod(X)**2) == 0
    for i in range(5):
        ratio = squares[3*i+2]*squares[(3*i+3) % 15]/X[i]**2
        assert sp.cancel(ratio - W[i-1]*W[(i+1) % 5]/W[i]**2) == 0
        assert sp.cancel(squares[3*i]*squares[(3*i+5) % 15] - X[i]**2) == 0
        middle_product = squares[3*i+1]*squares[(3*i+7) % 15]
        assert sp.cancel(middle_product - Y[i]**2*Y[(i+2) % 5]*Y[(i+3) % 5] /
                         (X[(i+2) % 5]*X[(i+4) % 5])) == 0
        left_product = squares[3*i]*squares[(3*i+6) % 15]
        right_product = squares[3*i+2]*squares[(3*i+8) % 15]
        assert sp.cancel(left_product - X[i]*X[(i+2) % 5]*Y[i]/Y[(i+1) % 5]) == 0
        assert sp.cancel(right_product - X[i-1]*X[(i+1) % 5]*Y[i]/Y[i-1]) == 0

        # Sections 39–41. Recover all ratios from the indexed gap products.
        assert sp.cancel(right[i]/left[i] - W[i-1]/W[i]) == 0
        j, k, l, m = ((i+v) % 5 for v in range(1, 5))
        assert sp.cancel(K2[i]*K2[j] - ratio*X[i]**4) == 0
        assert sp.cancel(middle[k]*middle[m]*ratio - (Y[m]*Y[i]/X[i])**2) == 0
        prefactor = X[i]**2/(Y[m]*Y[i])
        assert sp.cancel(X[i]**2*right[k]*left[m] - prefactor*Y[k]**2*X[j]*X[m]) == 0
        assert sp.cancel(X[i]**2*K2[l] - prefactor*X[l]*X[k]*Y[l]*Y[j]) == 0

        # Sections 42 and 44. Check the ratios and both adjacent products.
        s2 = right[j]*middle[k]/T[j]**2
        t2 = left[m]*middle[l]/T[l]**2
        assert sp.cancel(s2*K2[i] - (X[i]*Y[i]/T[j])**2) == 0
        assert sp.cancel(t2*K2[i] - (X[m]*Y[l]/T[l])**2) == 0
        assert sp.cancel(s2*K2[m] - X[i]*Y[m]*X[l]/Y[l]*(Y[k]/T[j])**2) == 0
        assert sp.cancel(t2*K2[j] - X[m]*Y[m]*X[j]/Y[i]*(Y[j]/T[l])**2) == 0
    A, B, C, D = sp.symbols("A B C D", real=True)
    E = sp.pi/2-A-B-C-D
    f = sp.sin
    difference = f(A)*f(C+D)*f(B+C) - f(B)*f(D+E)*f(E+A)
    rewritten = f(A-B)*f(C)*f(C+D) - f(B)*sp.cos(B)*f(E-C)
    assert sp.trigsimp(sp.expand_trig(difference-rewritten)) == 0


def check_regular_core():
    # Angles in units of pi/10. Each class has three successive quarter-turns.
    # The tuple stores horizontal angle and squared height. The centre is vertical.
    outer = sp.sin(sp.pi/10)
    middle = sp.sqrt(5)/2
    assert sp.simplify(sp.sin(sp.pi/5)**2/outer - middle) == 0
    rays = {"x": None}
    for k in range(10):
        rays[f"p{k}"] = (k, 0)
    for j in range(15):
        rays[(4*j) % 15] = ((5*j+j//3) % 20, middle if j % 3 == 1 else outer)
    angles = [rays[i][0] for i in range(15)]
    assert angles == sorted(set(angles))

    def perpendicular(u, v):
        if u is None or v is None:
            return (u or v)[1] == 0
        d = (u[0]-v[0]) % 20
        if not u[1]*v[1]:
            return d in (5, 15)
        if not 5 < d < 15:
            return False
        # The horizontal dot is negative, so squaring preserves equivalence.
        return sp.simplify(sp.cos(d*sp.pi/10)**2 - u[1]*v[1]) == 0

    edges = {frozenset((i, j)) for i, j in combinations(rays, 2)
             if perpendicular(rays[i], rays[j])}
    bases = {frozenset(b) for b in combinations(rays, 3)
             if all(frozenset(e) in edges for e in combinations(b, 2))}
    expected = {frozenset((i, i+5, i+10)) for i in range(5)}
    expected.update(frozenset(("x", f"p{i}", f"p{i+5}")) for i in range(5))
    assert bases == expected
    for j in range(2, 15, 3):
        assert frozenset((4*j % 15, 4*(j+1) % 15)) in edges
    chosen = {"x"} | {i for i in range(15) if rays[i][1] > 1}
    assert all(len(chosen & b) == 1 for b in bases)
    assert all(not e <= chosen for e in edges)
    print(f"Regular core: {len(rays)} rays, {len(edges)} edges, {len(bases)} bases.")
    print("Independent transversal: x and", sorted(chosen - {"x"}))


if __name__ == "__main__":
    check_split()
    check_gap_relations()
    print("Half-turn and pentagon identities verified.")
    check_regular_core()
