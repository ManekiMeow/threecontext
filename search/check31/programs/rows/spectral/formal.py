"""Own formal Hermitian example of sizes 10+10+11: random triangle-free graph with degrees 3..5
towards every other context (fives of every family), random probabilities, complex edge
values with the state equations, a few edges with value zero. Indefinite: identities only."""
import numpy as np, pickle, sys
sizes = (10, 10, 11)
ctx = np.repeat([0, 1, 2], sizes)
blocks = [list(np.flatnonzero(ctx == k)) for k in range(3)]
def graph(rng):
    N = np.zeros((31, 31), int)
    pairs = [(i, j) for i in range(31) for j in range(i+1, 31) if ctx[i] != ctx[j]]
    for i, j in pairs:
        if rng.random() < .37: N[i, j] = N[j, i] = 1
    def cost(N):
        tri = np.trace(N@N@N)/6
        deg = np.array([[N[i, b].sum() for b in blocks] for i in range(31)], float)
        pen = 0.
        for i in range(31):
            for k in range(3):
                if k != ctx[i]: pen += max(0, 3-deg[i, k])**2+max(0, deg[i, k]-5)**2
        return tri+1.0*pen
    c = cost(N); T = 1.0
    for it in range(60000):
        i, j = pairs[rng.integers(len(pairs))]
        N[i, j] ^= 1; N[j, i] ^= 1
        if rng.random() < .5:   # move an edge
            a, b = pairs[rng.integers(len(pairs))]
            N[a, b] ^= 1; N[b, a] ^= 1
        else: a = None
        d = cost(N)
        if d <= c or rng.random() < np.exp((c-d)/T): c = d
        else:
            N[i, j] ^= 1; N[j, i] ^= 1
            if a is not None: N[a, b] ^= 1; N[b, a] ^= 1
        T = max(.03, T*.9998)
        if c == 0: return N
    return None
def values(N, rng, zeros=4):
    p = np.zeros(31)
    for b in blocks:
        w = 1+.25*rng.uniform(-1, 1, len(b)); p[b] = w/w.sum()
    G = np.diag(p).astype(complex)
    for x in range(3):
        for y in range(x+1, 3):
            E = [(i, j) for i in blocks[x] for j in blocks[y] if N[i, j]]
            M = np.zeros((31, len(E)))
            for k, (i, j) in enumerate(E): M[i, k] = M[j, k] = 1
            rows = blocks[x]+blocks[y]; M = M[rows]; rhs = p[rows]
            drop = list(rng.choice(len(E), zeros, replace=False)); keep = [k for k in range(len(E)) if k not in drop]
            sol, *_ = np.linalg.lstsq(M[:, keep], rhs, rcond=None)
            if np.abs(M[:, keep]@sol-rhs).max() > 1e-12: return None
            u, s, vt = np.linalg.svd(M[:, keep]); null = vt[(s > 1e-10).sum():]
            z = sol+.03*(rng.normal(size=len(null))+1j*rng.normal(size=len(null)))@null
            full = np.zeros(len(E), complex); full[keep] = z
            for (i, j), v in zip(E, full): G[i, j] = v; G[j, i] = np.conj(v)
    return G
def check(N, G):
    A = [np.diag((ctx == k).astype(float)) for k in range(3)]
    one = [(ctx == k).astype(float) for k in range(3)]
    return max(np.abs(G@one[0]-G@one[k]).max() for k in (1, 2)), np.trace(N@N@N)
if __name__ == "__main__":
    seed = int(sys.argv[1]); rng = np.random.default_rng(seed)
    N = None
    while N is None: N = graph(rng)
    while True:
        G = values(N, rng)
        if G is not None: break
    deg = [[int(N[i, b].sum()) for b in blocks] for i in range(31)]
    print("state defect, triangles", check(N, G))
    print("degrees", deg)
    print("identical lists", sum((N[i]==N[j]).all() for i in range(31) for j in range(i)))
    pickle.dump((sizes, N, G), open(f"formal{seed}.pkl", "wb"))
