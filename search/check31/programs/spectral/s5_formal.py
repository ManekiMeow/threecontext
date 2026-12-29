"""S5, end to end. The row builders joint_limits.apply, joint_angles.apply, joint_angles.localize, joint_spectral.frame_cut,
joint_frame.apply and joint_spectral.rank_cut are run on a stub bank that records names only. The names are evaluated on the formal
data (sizes 10,10,11, complex, triangle-free support, degrees 3..5, some edges zero), and the rows are compared with direct formulas
in which A, B are the two TENS and C is the ELEVEN."""
import sys, itertools, pickle
import numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, "../../../unequal/")
import joint_limits, joint_angles, joint_spectral, joint_frame
from unequal import Form
worst = {}
def eq(n, x, y): x, y = np.asarray(x, float), np.asarray(y, float); assert x.shape == y.shape, n; worst[n] = max(worst.get(n, 0), float(np.max(np.abs(x-y)/(1+np.abs(y)))))
for seed in (1, 2, 3):
    size, N, G = pickle.load(open(f"../rows/spectral/formal{seed}.pkl", "rb")); size = tuple(size)
    ctx = np.repeat([0, 1, 2], size); idx = [np.flatnonzero(ctx == k) for k in range(3)]; p = np.diag(G).real; g = np.eye(31)/np.sqrt(p)
    P = [sum(np.outer(g[:, i], g[:, i].conj()@G) for i in b) for b in idx]; psi = (ctx == 0).astype(float); J = np.outer(psi, psi@G); I = np.eye(31)
    ip = lambda x, y: (x.conj()@G@y).real
    T0 = (2*(P[0]+P[1]+P[2])-3*I); T0 = T0@T0
    phys = lambda o: [q for q in itertools.permutations(range(3)) if tuple(size[i] for i in q) == o]
    dg = lambda q, i: (int(N[i, idx[q[1]]].sum()), int(N[i, idx[q[2]]].sum()))
    class Pr:
        colours = (0, 0); edges = ()
        def __init__(s, d): s.d = d
        def degree(s, i=0): return s.d
    class V:
        def __init__(s, o, bank): s.context_sizes = o; s.bank = bank; s.pairs = {d: Pr(d) for d in sorted({dg(q, i) for q in phys(o) for i in idx[q[0]]})}
        def rows(s, *a): return []
    class Bank:
        def __init__(s): s.context_sizes = size; s.aut = [0, 1]; s.ids = {}; s.eq = []; s.pos = []; s.blocks = []; s.one = Form({0: 1}); s.views = {o: V(o, s) for o in set(itertools.permutations(size))}; s.spectral_traces = [s.var("Q")]
        def var(s, *n): return Form({s.ids.setdefault(n, len(s.ids)+1): 1})
    mean = lambda o, d, f: sum(f(q, g[:, i]) for q in phys(o) for i in idx[q[0]] if dg(q, i) == d)/(o[0]*len(phys(o)))
    fun = {"t": lambda q, x: 10*ip(psi, x)**2, "r": lambda q, x: 1., "q": lambda q, x: ip(P[q[1]]@x, P[q[1]]@x),
           "K": lambda q, x: ip(P[q[0]]@P[q[1]]@x, P[q[0]]@P[q[1]]@x), "C": lambda q, x: ip(P[q[2]]@P[q[1]]@x, P[q[2]]@P[q[1]]@x),
           "U": lambda q, x: ip(P[q[0]]@P[q[1]]@x, P[q[0]]@P[q[2]]@x), "X": lambda q, x: ip(P[q[2]]@P[q[1]]@x, P[q[1]]@P[q[2]]@x),
           "B": lambda q, x: sum(abs(g[:, j].conj()@G@(T0-9*J)@x)**2 for j in idx[q[0]])-ip(x, (T0-9*J)@x)**2}   # off-diagonal squares of T=S^2
    Q = sum(np.trace(X@Y) for X, Y in itertools.permutations(P, 2)).real
    def value(n):
        if n == ("Q",): return Q
        if n[:2] == ("joint", "half_second"): return mean(*n[2], lambda q, x: 100*ip(psi, x)**4)/2
        if n[1] == "root": return mean(n[3], n[4], fun[n[2]])/joint_spectral.SCALE[n[2]]
        def f(q, x):
            y = x
            for ch in reversed(n[4]): y = P[q["abc".index(ch)]]@y
            return ip(x, y)
        return mean(n[2], n[3], f)
    cache = {}
    def ev(s, form):
        inv = {j: n for n, j in s.ids.items()}; out = 0.
        for j, c in form.items():
            if j and inv[j] not in cache: cache[inv[j]] = value(inv[j])
            out += float(c)*(cache[inv[j]] if j else 1.)
        return out
    a, b, c = (X-J for X in P); tr = lambda *M: np.trace(np.linalg.multi_dot(M) if len(M) > 1 else M[0]).real
    d2 = tr(a, b)-4+4*tr(a, c, b, c)
    s = Bank(); joint_limits.apply(s, sign_gap=False, floors=False)
    eq("joint_limits.py:28 rows 2-4", [ev(s, f) for f in s.pos[1:]], [500*(Q-18)-1000*d2, 1117*(22-Q)-2000*d2-234, 500*(22-Q)-117])
    m = [9, tr(a, b), tr(a, b, a, b), tr(a, b, a, b, a, b)]
    eq("joint_angles.py:34 moments", [[ev(s, x) for x in r] for r in s.blocks[0]], [[9997*m[i+j]-10000*m[i+j+1] for i in (0, 1)] for j in (0, 1)])
    k = 1
    for o, u, v in (((10, 10, 11), "a", "b"), ((10, 10, 11), "b", "a"), ((11, 10, 10), "b", "c")):
        for d in sorted(s.views[o].pairs):
            basis = [""]+[w for w in "bc" if w != u]
            def blk(x, y):
                def f(q, z):
                    X = {l: P[q["abc".index(l)]] for l in "abc"}; assert size[q["abc".index(u)]] == size[q["abc".index(v)]] == 10
                    l, r = (z if w == "" else X[w]@z for w in (x, y)); W = 9997*X[u]-10000*X[u]@X[v]@X[u]+3*J; return 10*ip(l, W@r)
                return mean(o, d, f)
            eq("joint_angles.py:47 blocks", [[ev(s, x) for x in r] for r in s.blocks[k]], [[blk(x, y) for y in basis] for x in basis]); k += 1
    assert k == len(s.blocks); nb = k
    s = Bank(); joint_angles.apply(s)
    eq("joint_angles.py:77 rows", [ev(s, f) for f in s.pos], [14-4*tr(a, b, a, b)-2*tr(c, a+b), 29*(22-Q)-24*d2, 72*d2-1, 1649-75*Q])
    s = Bank(); F3 = P[0]+P[1]+P[2]; S3 = 2*F3-3*I
    for cf in (joint_spectral.FRAME_POLYNOMIAL, joint_frame.POLYNOMIAL): joint_spectral.frame_trace(s, cf)
    joint_spectral.frame_cut(s); joint_frame.apply(s); assert len(s.pos) == 2
    for row, cf, bd in zip(s.pos, ((0, 53, 0, -170, -43, 151, 50), (0, 29, 0, -100, -1, 84, 25)), (164, 148)):
        M = np.zeros((31, 31), complex)
        for x in reversed(cf): M = M@S3+x*I
        eq(f"frame bound {bd}", ev(s, row), 2*bd-2*(np.trace(F3@M).real-3*sum(x*3**e for e, x in enumerate(cf))))
    s = Bank(); joint_spectral.rank_cut(s); assert len(s.pos) == 1
    X = P[2]@(T0-9*J)@P[2]; eq("joint_spectral.py:583 rank cut on the ELEVEN", ev(s, s.pos[0]), 900*np.trace(X@X).real-1000)
    print("seed", seed, "classes", {o: len(v.pairs) for o, v in s.views.items()}, "localizing blocks", nb)
for k, v in worst.items(): print(f"{v:8.1e}  {k}")
