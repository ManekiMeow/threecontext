"""S5. Which contexts do the rows of joint_limits.py:28, joint_angles.py:34,47,77 and joint_spectral.py:583 speak about?
The programs are run on a stub bank that only records variable names. The names are then evaluated on random projections
A,B (ten events each) and C (eleven events) with a common state, and compared with formulas written for the pair (A,B) = the two tens."""
import sys, itertools
import numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, "../../../unequal/")
import joint_limits, joint_angles, joint_spectral
from unequal import Form
rng = np.random.default_rng(11); D = 33; cx = True
psi = np.zeros(D, complex); psi[0] = 1
def context(n):
    X = rng.normal(size=(D, n-1))+1j*rng.normal(size=(D, n-1)); X[0] = 0; q, _ = np.linalg.qr(X)
    U, _ = np.linalg.qr(rng.normal(size=(n, n))+1j*rng.normal(size=(n, n)))
    return np.column_stack([psi, q])@U.T                    # orthonormal basis of a space that contains psi
ctx = [context(10), context(10), context(11)]; P = [X@X.conj().T for X in ctx]; J = np.outer(psi, psi.conj()); size = (10, 10, 11)
cls = [np.arange(n) % 2 for n in size]                      # an arbitrary splitting into two "degree classes"
deg = {0: (3, 3), 1: (4, 4)}
class Pr:
    def __init__(s, d): s.d = d; s.colours = (0, 0); s.edges = ()
    def degree(s, i=0): return s.d
class V:
    def __init__(s, o, bank=None): s.context_sizes = o; s.bank = bank; s.pairs = {k: Pr(d) for k, d in deg.items()}
    def rows(s, *a): return []
class Bank:
    def __init__(s): s.context_sizes = size; s.aut = [0, 1]; s.ids = {}; s.eq = []; s.pos = []; s.blocks = []; s.one = Form({0: 1}); s.views = {o: V(o, s) for o in set(itertools.permutations(size))}
    def var(s, *n): return Form({s.ids.setdefault(n, len(s.ids)+1): 1})
def phys(o): return [p for p in itertools.permutations(range(3)) if tuple(size[i] for i in p) == o]
def root_mean(o, d, f):                                     # mean over physical orders and roots, class indicator inside
    v = []
    for p in phys(o):
        for i in range(o[0]): v.append(f(p, ctx[p[0]][:, i]) if deg[cls[p[0]][i]] == d else 0.)
    return float(np.mean(v))
def value(name):
    if name[:2] == ("joint", "half_second"): return root_mean(*name[2], lambda p, g: 100*abs(g[0])**4)/2
    if name == ("Q",): return sum(np.trace(P[x]@P[y]).real for x, y in itertools.permutations(range(3), 2))
    kind = name[1]
    if kind == "root":
        _, _, nm, o, d = name; scale = joint_spectral.SCALE[nm]
        if nm == "t": return root_mean(o, d, lambda p, g: 10*abs(g[0])**2)/scale
        if nm in ("q",): return root_mean(o, d, lambda p, g: np.linalg.norm(P[p[1]]@g)**2)/scale
        if nm == "r": return root_mean(o, d, lambda p, g: 1.)/scale
        if nm == "K": return root_mean(o, d, lambda p, g: np.linalg.norm(P[p[0]]@P[p[1]]@g)**2)/scale
        if nm == "C": return root_mean(o, d, lambda p, g: np.linalg.norm(P[p[2]]@P[p[1]]@g)**2)/scale
        if nm == "U": return root_mean(o, d, lambda p, g: np.vdot(P[p[0]]@P[p[1]]@g, P[p[0]]@P[p[2]]@g).real)/scale
        if nm == "X": return root_mean(o, d, lambda p, g: np.vdot(P[p[2]]@P[p[1]]@g, P[p[1]]@P[p[2]]@g).real)/scale
        if nm == "B":                                       # sum over j != i of |<g_i,T g_j>|^2
            return root_mean(o, d, lambda p, g: sum(abs(np.vdot(g, T0@h))**2 for h in ctx[p[0]].T)-np.vdot(g, T0@g).real**2)/scale
        raise KeyError(name)
    _, _, o, d, u = name
    def f(p, g):
        v = g
        for ch in reversed(u): v = P[p["abc".index(ch)]]@v
        return np.vdot(g, v).real
    return root_mean(o, d, f)
def ev(s, form):
    inv = {j: n for n, j in s.ids.items()}; return sum(x*(1. if j == 0 else value(inv[j])) for j, x in form.items())
A, B, C = P; I = np.eye(D); S0 = 2*(A+B+C)-3*I-3*J; T0 = S0@S0; tr = lambda *M: np.trace(np.linalg.multi_dot(M) if len(M) > 1 else M[0]).real-1  # off the state
Q = value(("Q",)); d2 = tr(A, B)-4+4*tr(A, C, B, C)
s = Bank(); s.spectral_traces = [s.var("Q")]
joint_limits.apply(s, sign_gap=False, floors=False)
want = [0, 500*(Q-18)-1000*d2, 1117*(22-Q)-2000*d2-234, 500*(22-Q)-117]
got = [ev(s, f) for f in s.pos]; print("joint_limits.py:28 rows", np.allclose(got, want), "(first row: empty stub sum)")
# localize: moment block, then per (order, tested projection u, other projection v)
lam = np.linalg.eigvalsh((A-J)@(B-J)@(A-J))[::-1][:9]
blk = [[[ev(s, x) for x in r] for r in b] for b in s.blocks]
M0 = [[sum((9997-10000*l)*l**(i+j) for l in lam) for j in (0, 1)] for i in (0, 1)]
print("joint_angles.py:34 moments of the nine squared cosines of the two TENS:", np.allclose(blk[0], M0))
def test_block(o, u, v, d):
    basis = [""]+[w for w in "bc" if w != u]; out = np.zeros((len(basis),)*2)
    for p in phys(o):
        X = dict(zip("abc", p)); Pu, Pv = P[X[u]], P[X[v]]; assert size[X[u]] == size[X[v]] == 10
        W = 10*(9997*Pu-10000*Pu@Pv@Pu+3*J); G = np.array([[deg[c] == d for c in cls[p[0]]]]).astype(float)[0]
        for i in range(o[0]):
            if not G[i]: continue
            g = ctx[p[0]][:, i]; vec = [g if w == "" else P[X[w]]@g for w in basis]
            out += np.array([[np.vdot(x, W@y).real for y in vec] for x in vec])
            # <g,BCg> = 0 for every event when the graph is triangle free; the program drops this word, so it is removed here too
            if u == "b": z = 10*9997*np.vdot(g, P[X["b"]]@P[X["c"]]@g).real; out[0, 1] -= z; out[1, 0] -= z
    return out/(o[0]*len(phys(o)))
exp = [test_block(o, u, v, d) for o, u, v in (((10, 10, 11), "a", "b"), ((10, 10, 11), "b", "a"), ((11, 10, 10), "b", "c")) for d in sorted(deg.values())]
print("joint_angles.py:47 blocks", len(exp), "all equal to r P_u - P_u P_v P_u + (1-r)J with u,v the two tens:", len(blk)-1 == len(exp) and all(np.allclose(x, y) for x, y in zip(blk[1:], exp)))
s = Bank(); s.spectral_traces = [s.var("Q")]; joint_angles.apply(s); got = [ev(s, f) for f in s.pos]
R = lambda X: X-J
want = [14-4*np.trace(R(A)@R(B)@R(A)@R(B)).real-2*np.trace(R(C)@(R(A)+R(B))).real, 29*(22-Q)-24*d2, 72*d2-1, 1649-75*Q]
print("joint_angles.py:77 rows, A,B the two tens:", np.allclose(got, want))
s = Bank(); joint_spectral.rank_cut(s); used = {n[3] if n[0] == "spectral" else n[2][0] for n in s.ids}; k = [dict(f)[0] for f in s.pos]
diag = np.array([1-9*abs(g[0])**2 for g in ctx[2].T]); offd = ctx[2].conj().T@T0@ctx[2]
# the stub has no support condition, so <g_i,T g_i> is not 1-9p_i here; the program uses 1-9p_i, true for triangle-free supports
want = 9*100*(float(sum(diag**2))+float((abs(offd)**2).sum()-(abs(np.diag(offd))**2).sum()))-1000
print("joint_spectral.py:583 rank_cut:", len(s.pos), "row, orders", used, "constant", k, "equal to 900 |CTC|^2-1000 with C the ELEVEN:", np.isclose(ev(s, s.pos[0]), want))
