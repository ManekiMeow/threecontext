"""S1. Exact checks for: F <= 41/20 off the state, Q <= 22, and the two trace inequalities (164, 148) at ranks 9,9,10.
Own code. Polynomial bounds by Bernstein coefficients with bisection (Fractions); the predecessor used Sturm sequences."""
from fractions import Fraction as Q
from math import comb
import itertools, random, re, sys
OK = []
def T(name, c): OK.append(bool(c)); print(("ok   " if c else "FAIL ")+name)
def add(*ps):
    n = max(map(len, ps)); return [sum((p[i] for p in ps if i < len(p)), Q(0)) for i in range(n)]
def mul(p, q):
    r = [Q(0)]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q): r[i+j] += Q(a)*b
    return r
def sc(c, p): return [Q(c)*x for x in p]
def comp(p, a, b):                      # p(a+b x)
    r = [Q(0)]
    for c in reversed(p): r = add(mul(r, [Q(a), Q(b)]), [Q(c)])
    return r
def val(p, x):
    r = Q(0)
    for c in reversed(p): r = r*x+c
    return r
def bern(p, l, h):
    p = comp(p, l, Q(h)-Q(l)); n = len(p)-1
    return [sum(p[i]*Q(comb(k, i), comb(n, i)) for i in range(k+1)) for k in range(n+1)]
def halves(b):
    left, right = [], []; b = list(b)
    while b:
        left.append(b[0]); right.append(b[-1]); b = [(x+y)/2 for x, y in zip(b, b[1:])]
    return left, right[::-1]
def nonneg(p, l, h, depth=22):
    st = [(bern(p, l, h), 0)]
    while st:
        b, k = st.pop()
        if min(b) >= 0: continue
        if b[0] < 0 or b[-1] < 0 or k == depth: return False
        u, v = halves(b); st += [(u, k+1), (v, k+1)]
    return True
def ge(name, p, l, h, low, slope=0, touch=None):
    """p(z) >= low + slope z on [l,h]; the interval is split at the point where equality holds (interior double root)."""
    q = add(p, [-Q(low), -Q(slope)])
    if touch is None: return T(name, nonneg(q, l, h))
    T(name+f"  [equality at z={touch}]", val(q, touch) == 0 == val([i*c for i, c in enumerate(q)][1:], touch) and nonneg(q, l, touch) and nonneg(q, touch, h))
def same(p, q): return not any(add(p, sc(-1, q)))

f = [0, 0, 3, -1]; g = [0, 0, 3, 1]                      # cost of a negative entry -u, of a positive entry v
D = lambda p: [i*c for i, c in enumerate(p)][1:]
a = Q(11, 10)
print("-- F < 41/20 and Q <= 22 (budget 2(N-27) = 8, kept dimension 19)")
ge("f(1+t) >= 2+2t on [0,1]", comp(f, 1, 1), 0, 1, 2, 2)
T("g(11/10)+2+2 > 8 (second entry <= -1 impossible)", val(g, a) > 4)
T("tangent slope f'(a/3) < 2", val(D(f), a/3) < 2)
T("case x<=2: g(a)+2+3f(a/3) = 8+26/1125", val(g, a)+2+3*val(f, a/3) == 8+Q(26, 1125))
ge("case 2<x<=2.1: f(x)+g(a) > 8", f, 2, Q(21, 10), 8-val(g, a)+Q(1, 100))
ge("case 2.1<=x<=3: x^2 >= g'(x-1-a)", add([0, 0, 1], sc(-1, comp(D(g), -1-a, 1))), Q(21, 10), 3, 0)
T("f(x)+g(a)+g(x-1-a)-8 = 3(x+1)(31-10x)/100 > 0 on [2.1,3]", same(add(f, comp(g, -1-a, 1), [val(g, a)-8]), sc(Q(3, 100), mul([1, 1], [31, -10]))))
j = [0, 0, 1, Q(1, 4)]
T("j(t) = 2(g-sq)(t/2)", same(j, sc(2, comp(add(g, [0, 0, -1]), 0, Q(1, 2)))))
ge("x^2 >= j'(x-1) on [2,3]", add([0, 0, 1], sc(-1, comp(D(j), -1, 1))), 2, 3, 0)
ge("x^2(x-2)-j(x-1) <= 3 on [2,3]", add([3], [0, 0, 2, -1], comp(j, -1, 1)), 2, 3, 0)
T("two entries <= -2 impossible: min of 4(4-z)+3z^2/4 is 32/3 > 8", 4*(4-Q(8, 3))+Q(3, 4)*Q(8, 3)**2 == Q(32, 3) and Q(32, 3) > 8)
ge("f(t) >= 4(3-t) on [2,3]", f, 2, 3, 12, -4)
T("4Q = 8N-9d+w-Delta = 77+(w-Delta) at N=31, d=19, so w-Delta<=11 gives Q<=22", 8*31-9*19 == 77 and Q(77+11, 4) == 22)

print("-- the two trace inequalities at ranks 9,9,10 (28 = 19 kept + 9 discarded)")
SRC = "../../../unequal/"
P = eval(re.search(r"FRAME_POLYNOMIAL = (\(.*?\))", open(SRC+"joint_spectral.py").read()).group(1))
R = eval(re.search(r"^POLYNOMIAL = (\(.*?\))", open(SRC+"joint_frame.py").read(), re.M).group(1))
print("   P =", P, " R =", R)
def L(p, al, be): return mul([3, 1], add([al, 0, be], sc(-1, p)))
N1, N3 = 28, 4                                           # tr F and tr F s^2 off the state
E, M = Q(11, 10), Q(27, 10)
A, H = L(P, 122, 57), L(P, 159, 1500)
ge("P,I  main entries L>=364 on [-2,1.1]", A, -2, E, 364)
ge("P,I  L>=412 on [-2.7,-1]", A, -M, -1, 412)
ge("P,I  L>=-1/5 on [-3,-1]", A, -3, -1, Q(-1, 5))
ge("P,II H>=477 on [-2,1.1]", H, -2, E, 477, touch=0)
ge("P,II H>=11914 z-5442 on [0,1.1]", H, 0, E, -5442, 11914, touch=1)
ge("P,II H>=11914(3+z) on [-3,-2.7]", H, -3, -M, 3*11914, 11914)
up = N1*122+N3*57-(18*364+412-Q(9, 5))/2; print("   case x<=2.7: tr F P <=", up, "=", float(up)); T("   < 164", up < 164)
up = N1*159+N3*1500-Q(16*477-2*5442+2*11914, 2); print("   case x>=2.7: tr F P <=", up); T("   = 164 = 191-27", up == 164 == 191-27)
A, B, C = L(R, 40, 31), L(R, 87, 76), L(R, 87, 900)
ge("R,I  L>=231/2 on [-2,1]", A, -2, 1, Q(231, 2))
ge("R,I  L>=120 on [-2.7,-1]", A, -M, -1, 120)
ge("R,I  L>=-1/20 on [-3,-1]", A, -3, -1, Q(-1, 20))
ge("R,II L>=261 on [-2,1.1]", B, -2, E, 261, touch=0)
ge("R,II L+28z>=1299/5 on [-2,0]", B, -2, 0, Q(1299, 5), -28)
ge("R,II L+28z>=449 on [1,1.1]", B, 1, E, 449, -28)
ge("R,II L+28z>=2759/10 on [-2.7,-1]", B, -M, -1, Q(2759, 10), -28)
ge("R,II L>=0 on [-3,-1]", B, -3, -1, 0)
ge("R,III L>=261 on [-2,1.1]", C, -2, E, 261, touch=0)
ge("R,III L>=6970z-3170 on [0,1.1]", C, 0, E, -3170, 6970, touch=1)
ge("R,III L>=6970(3+z) on [-3,-2.7]", C, -3, -M, 3*6970, 6970)
for nm, x in (("I", N1*40+N3*31-(18*Q(231, 2)+120-Q(9, 20))/2), ("II", N1*87+N3*76-(14*261+3*Q(1299, 5)+449+Q(2759, 10)+28)/2),
              ("III", N1*87+N3*900-Q(16*261-2*3170+2*6970, 2))):
    print("   case", nm, ": tr F R <=", x, "=", float(x)); T("   <= 148", x <= 148)
T("equality: s = 1,1 (F=2), s = 0 sixteen times (F=3/2): trace 28, budget 8, 4Q=88, values 164 and 148", 2*2+16*Q(3, 2) == 28 and 2*4 == 8 and 2*1+16*0-9*18+248 == 88 and 4*val(P, 1) == 164 and 4*val(R, 1) == 148)

print("-- word expansion used by frame_trace, exact rational projections with a common vector")
sys.path.insert(0, SRC); sys.dont_write_bytecode = True
from joint_spectral import expand, bounds
T("bounds((10,10,11)) = (41,88) for every order", all(bounds(o) == (41, 88) for o in itertools.permutations((10, 10, 11))))
def inv(M):
    n = len(M); M = [list(map(Q, r))+[Q(i == k) for k in range(n)] for i, r in enumerate(M)]
    for c in range(n):
        k = next(r for r in range(c, n) if M[r][c]); M[c], M[k] = M[k], M[c]; d = M[c][c]; M[c] = [x/d for x in M[c]]
        for r in range(n):
            if r != c and M[r][c]: t = M[r][c]; M[r] = [x-t*y for x, y in zip(M[r], M[c])]
    return [r[n:] for r in M]
mm = lambda X, Y: [[sum(x*y for x, y in zip(r, c)) for c in zip(*Y)] for r in X]
def proj(X): Xt = [list(r) for r in zip(*X)]; return mm(mm(X, inv(mm(Xt, X))), Xt)
tr = lambda X: sum(X[i][i] for i in range(len(X)))
rnd = random.Random(5); n = 6
psi = [1]+[0]*(n-1)
def ctx(r): return proj([[psi[i]]+[rnd.randint(-3, 3) for _ in range(r-1)] for i in range(n)])
Ps = [ctx(3), ctx(3), ctx(4)]
Fm = [[sum(X[i][k] for X in Ps) for k in range(n)] for i in range(n)]; I = [[Q(i == k) for k in range(n)] for i in range(n)]
Sm = [[2*Fm[i][k]-3*I[i][k] for k in range(n)] for i in range(n)]
for nm, p in (("P", P), ("R", R)):
    V = [[Q(0)]*n for _ in range(n)]
    for c in reversed(p): V = mm(V, Sm); V = [[V[i][k]+c*I[i][k] for k in range(n)] for i in range(n)]
    direct = 2*(tr(mm(Fm, V))-3*val(p, 3))              # twice the trace off the state
    tot = Q(0)
    for o in itertools.permutations(range(3)):
        for u, w in expand(tuple(p)):
            X = Ps[o[0]]
            for ch in u: X = mm(X, Ps[o["abc".index(ch)]])
            tot += w*tr(X)
    T(f"frame_trace formula for {nm}: exact equality", tot-6*val(p, 3) == direct)
print("ALL", all(OK), len(OK))
