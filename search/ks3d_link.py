# Three-context graphs from ray sets in dimension 3 (RESULTS.md 4.8).
# A ray set R in C^3 with orthogonality graph O and a labelling L: R -> subsets of {0,1,2} give the graph H_L, the
# subgraph of the categorical product O x K3 induced on {(r, i): i in L(r)}.  Context i = rays carrying label i.
#   * H_L is 3-partite and maps homomorphically to O, so theta(complement) <= 3: the rays are a dual certificate.
#   * H_L is triangle-free iff no orthogonal basis {u, v, w} of R has distinct representatives in L(u), L(v), L(w).
# H33 is H_L for the 21 rays of the Hesse SIC (label {0}) and the 12 MUB vectors (label {1,2}).
#   python3 search/ks3d_link.py h33                 checks that, and the dual face of H33
#   python3 search/ks3d_link.py scan hesse|yuoh     all maximal labellings (exhaustive)
#   python3 search/ks3d_link.py anneal peres|cube SEED STEPS
import sys, itertools, random, math, numpy as np, cvxpy as cp, networkx as nx, scipy.sparse as sp
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from affine_ghz import net, gram

def hesse():
    """9 Hesse SIC vectors f_a and 12 MUB vectors m_l of C^3; f_a is orthogonal to m_l iff a lies on l."""
    w = np.exp(2j * np.pi / 3); tau = -np.exp(1j * np.pi / 3)
    X = np.roll(np.eye(3), 1, axis=0); Z = np.diag([1, w, w * w])
    D = lambda a: tau ** (a[0] * a[1]) * np.linalg.matrix_power(X, a[0]) @ np.linalg.matrix_power(Z, a[1])
    Par = np.zeros((3, 3)); Par[[0, 2, 1], [0, 1, 2]] = 1
    pts, lines = net(3, 4)
    A = {a: D(a) @ Par @ D(a).conj().T for a in pts}
    f = [np.linalg.eigh((np.eye(3) - A[a]) / 2)[1][:, -1] for a in pts]
    m = [np.linalg.eigh(sum(A[a] for a in L) / 3)[1][:, -1] for _, L in lines]
    return np.array(f + m)

def yuoh():
    v = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 1, 1), (0, 1, -1), (1, 0, 1), (1, 0, -1), (1, 1, 0), (1, -1, 0),
         (1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)]
    return np.array(v, dtype=float)

def rays_from(vectors):
    out = []
    for v in vectors:
        v = np.array(v, dtype=float); v /= np.linalg.norm(v)
        if not any(abs(abs(v @ u) - 1) < 1e-9 for u in out): out.append(v)
    return np.array(out)

def peres():
    s = math.sqrt(2); base = [(1, 0, 0), (0, 1, 1), (0, 1, -1), (0, 1, s), (0, 1, -s), (0, s, 1), (0, s, -1),
                              (1, 1, s), (1, 1, -s), (1, -1, s), (1, -1, -s)]
    return rays_from([tuple(b[i] for i in p) for b in base for p in itertools.permutations(range(3))])

def cube():
    """The 49 rays with integer coordinates of largest modulus 2 (a Kochen-Specker set in R^3)."""
    return rays_from([v for v in itertools.product(range(-2, 3), repeat=3) if max(map(abs, v)) == 2])

SETS = {"hesse": hesse, "yuoh": yuoh, "peres": peres, "cube": cube}

def orth(R):
    G = np.abs(R.conj() @ R.T); O = (G < 1e-9).astype(int); np.fill_diagonal(O, 0)
    tri = [t for t in itertools.combinations(range(len(R)), 3) if O[t[0], t[1]] and O[t[0], t[2]] and O[t[1], t[2]]]
    return O, tri

def sdr(a, b, c):                                   # masks a, b, c have distinct representatives
    return any(a >> i & 1 and b >> j & 1 and c >> k & 1 for i, j, k in itertools.permutations(range(3)))

def graph(O, L):
    V = [(r, i) for r in range(len(O)) for i in range(3) if L[r] >> i & 1]
    A = np.array([[int(i != j and O[r, s]) for (s, j) in V] for (r, i) in V])
    return V, A

def theta_bar(A):
    """theta of the complement: max sum(X), tr X = 1, X PSD and supported on the edges of A (sparse variables)."""
    n = len(A); E = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    rows = [i * n + i for i in range(n)] + [i * n + j for i, j in E] + [j * n + i for i, j in E]
    cols = list(range(n)) + [n + k for k in range(len(E))] * 2
    B = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n * n, n + len(E)))
    z = cp.Variable(n + len(E)); X = cp.reshape(B @ z, (n, n), order="F")
    p = cp.Problem(cp.Maximize(cp.sum(z[:n]) + 2 * cp.sum(z[n:])), [X >> 0, cp.sum(z[:n]) == 1])
    p.solve(solver=cp.CLARABEL)
    return p.value

def kochen_specker(O, tri):
    """True if no 0/1 colouring has exactly one 1 in every triangle and no two orthogonal 1s (backtracking)."""
    n = len(O); col = [None] * n
    def ok():
        for t in tri:
            c = [col[i] for i in t]
            if c.count(1) > 1 or c.count(0) == 3: return False
        return True
    def rec(i):
        if i == n: return True
        for c in (1, 0):
            if c and any(O[i, j] and col[j] == 1 for j in range(i)): continue
            col[i] = c
            if ok() and rec(i + 1): return True
        col[i] = None; return False
    order_ok = rec(0)
    return not order_ok

# ---------------------------------------------------------------------------------------------- H33 and its dual face
def h33():
    R = hesse(); O, tri = orth(R); L = [1] * 9 + [6] * 12
    V, A = graph(O, L); G, H, nP, nL = gram(3, 4)
    order = [(r, 0) for r in range(9)] + [(r, 1) for r in range(9, 21)] + [(r, 2) for r in range(9, 21)]
    idx = [V.index(v) for v in order]; A = A[np.ix_(idx, idx)]
    print("orthogonality graph of the 21 rays: edges", O.sum() // 2, " triangles", len(tri), "(the four MUB bases)")
    print("H_L equals H33 = H(3,4) with the same labelling:", np.array_equal(A, nx.to_numpy_array(H, dtype=int)))
    c = np.r_[np.full(9, 1 / 9), np.full(24, 1 / 12)]; ker = 33 - np.linalg.matrix_rank(G, tol=1e-9)
    # dual vectors u_v = P_v - 1/3 of a labelling by rays of C^3; complementary slackness: G @ (sqrt(c) u) = 0
    def dual(rays):
        rows = []
        for i, j in itertools.product(range(3), repeat=2):
            x = np.array([np.outer(r, r.conj())[i, j] - (i == j) / 3 for r in rays]) * np.sqrt(c)
            rows += [x.real, x.imag]
        return np.array(rows)
    e = np.eye(3); merc = dual([e[0]] * 9 + [e[1]] * 12 + [e[2]] * 12)
    hes = dual(list(R[:9]) + list(R[9:]) + list(R[9:]))
    cls = []                                         # points -> e0; lines of one parallel class -> another qubit basis
    for k in range(4):
        b = [(e[1] + e[2]) / math.sqrt(2) if j // 3 == k else e[1] for j in range(12)]
        cc = [(e[1] - e[2]) / math.sqrt(2) if j // 3 == k else e[2] for j in range(12)]
        cls.append(dual([e[0]] * 9 + b + cc))
    rk = lambda *M: np.linalg.matrix_rank(np.vstack(M), tol=1e-9)
    allv = np.vstack([merc, hes] + cls)
    print("dim ker(Gram) =", ker, " | all labellings annihilated by Gram:", np.allclose(G @ allv.T, 0, atol=1e-9))
    print("rank: 3-colouring", rk(merc), " Hesse", rk(hes), " both", rk(merc, hes), " with parallel classes", rk(allv))

# ------------------------------------------------------------------------------------------ exhaustive maximal scans
def maximal_labellings(n, tri):
    """All labellings maximal under bitwise inclusion among those with no triangle having distinct representatives.
    Maximality is decided inside each connected component of the triangle hypergraph; rays in no triangle get 7."""
    comp = nx.Graph(); comp.add_edges_from((t[0], x) for t in tri for x in t[1:]); parts = []
    for C in nx.connected_components(comp):
        C = sorted(C); T = [t for t in tri if t[0] in C]; pos = {r: k for k, r in enumerate(C)}
        by = {r: [t for t in T if max(t, key=pos.get) == r] for r in C}; found = []; cur = {}
        def rec(k):
            if k == len(C):
                for r in C:
                    for bit in range(3):
                        if not cur[r] >> bit & 1:
                            cur[r] |= 1 << bit
                            good = not any(sdr(*(cur[i] for i in t)) for t in T if r in t)
                            cur[r] ^= 1 << bit
                            if good: return
                found.append(dict(cur)); return
            r = C[k]
            for mask in range(8):
                cur[r] = mask
                if not any(sdr(*(cur[i] for i in t)) for t in by[r]): rec(k + 1)
            del cur[r]
        rec(0); parts.append(found)
    out = []
    for choice in itertools.product(*parts):
        L = [7] * n
        for part in choice:
            for r, mask in part.items(): L[r] = mask
        out.append(tuple(L))
    return out

def scan(name):
    R = SETS[name](); O, tri = orth(R); n = len(R)
    print(f"{name}: {n} rays, {O.sum() // 2} orthogonal pairs, {len(tri)} bases, Kochen-Specker: {kochen_specker(O, tri)}")
    Ls = maximal_labellings(n, tri); seen = {}; best = []
    if name == "hesse":                              # exact orbits under AGL(2,3) x S3 (contexts)
        pts, lines = net(3, 4); sets = [Lset for _, Lset in lines]; perms = []
        for a, b, c, d in itertools.product(range(3), repeat=4):
            if (a * d - b * c) % 3 == 0: continue
            for tx, ty in itertools.product(range(3), repeat=2):
                g = lambda p: ((a * p[0] + b * p[1] + tx) % 3, (c * p[0] + d * p[1] + ty) % 3)
                perms.append([sets.index(frozenset(g(p) for p in Lset)) for Lset in sets])
        arr = np.array([L[9:] for L in Ls]); code = np.full(len(arr), np.iinfo(np.int64).max); pw = 8 ** np.arange(12)
        for sg in itertools.permutations(range(3)):
            tb = np.array([sum((m >> i & 1) << sg[i] for i in range(3)) for m in range(8)])
            for pl in perms:
                img = np.empty_like(arr); img[:, pl] = tb[arr]; code = np.minimum(code, img @ pw)
        for cd, L in zip(code, Ls): seen.setdefault(int(cd), L)
        print(f"maximal triangle-free labellings: {len(Ls)}, orbits under AGL(2,3) x S3: {len(seen)}")
    else:
        seen = dict(enumerate(Ls)); print(f"maximal triangle-free labellings: {len(Ls)} (all solved)")
    for key, L in seen.items():
        V, A = graph(O, L); assert np.trace(A @ A @ A) == 0
        best.append((theta_bar(A), len(V), L))
    best.sort(reverse=True)
    for t, nv, L in best[:8]: print(f"   theta = {t:.6f}  events {nv}  context sizes {[sum(m >> i & 1 for m in L) for i in range(3)]}")
    return O, best

def shrink(O, L, tol=1e-5):
    """Greedy removal of events while theta stays 3."""
    L = list(L); items = [(r, i) for r in range(len(O)) for i in range(3) if L[r] >> i & 1]; random.shuffle(items)
    for r, i in items:
        L[r] ^= 1 << i
        if theta_bar(graph(O, L)[1]) < 3 - tol: L[r] ^= 1 << i
    return L

# ------------------------------------------------------------------------------------------------------ annealing
def anneal(name, seed, steps):
    random.seed(seed); R = SETS[name](); O, tri = orth(R); n = len(R); intri = sorted({i for t in tri for i in t})
    at = {r: [t for t in tri if r in t] for r in intri}
    def maximise(L):
        slots = [(r, b) for r in intri for b in range(3) if not L[r] >> b & 1]; random.shuffle(slots)
        for r, b in slots:
            L[r] |= 1 << b
            if any(sdr(*(L[i] for i in t)) for t in at[r]): L[r] ^= 1 << b
        return L
    val = lambda L: theta_bar(graph(O, L)[1])
    L = maximise([7 if r not in at else 0 for r in range(n)]); cur = val(L); best = (cur, list(L)); T0 = 0.02
    for s in range(steps):
        M = list(L)
        for r in random.sample(intri, random.choice((1, 2, 3))): M[r] &= random.randrange(8)
        M = maximise(M); v = val(M)
        if v >= cur or random.random() < math.exp((v - cur) / (T0 * (1 - s / steps) + 1e-9)): L, cur = M, v
        if cur > best[0]: best = (cur, list(L))
        if s % 100 == 0: print(f"step {s}: current {cur:.6f} best {best[0]:.6f}", flush=True)
    V, A = graph(O, best[1])
    print(f"{name} seed {seed}: best theta = {best[0]:.6f}, events {len(V)}, contexts "
          f"{[sum(m >> i & 1 for m in best[1]) for i in range(3)]}, triangle-free {np.trace(A @ A @ A) == 0}")
    print("labels:", best[1])

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "h33": h33()
    elif mode == "scan":
        O, best = scan(sys.argv[2])
        if best[0][0] > 3 - 1e-5:
            for t, nv, L in [b for b in best if b[0] > 3 - 1e-5][:6]:
                random.seed(1); S = shrink(O, L); V, A = graph(O, S)
                print(f"   shrunk {nv} -> {len(V)} events, contexts {[sum(m >> i & 1 for m in S) for i in range(3)]}, "
                      f"theta = {theta_bar(A):.6f}")
    elif mode == "kscheck":
        for name in sys.argv[2:]:
            R = SETS[name](); O, tri = orth(R)
            print(name, len(R), "rays,", O.sum() // 2, "orthogonal pairs,", len(tri), "bases, Kochen-Specker:", kochen_specker(O, tri))
    else: anneal(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
