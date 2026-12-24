"""Referee check of the counting in SEV-HALF8 / SEV-DEG: for bipartite graphs B (n = 10) x C (m >= 10) with all degrees in
{1,2,3} on both sides, D_C^B (b ~ b'' iff no common C-neighbour) is connected.  Random graphs + greedy search that tries to
make D disconnected (maximise the number of covered pairs across a fixed small S)."""
import numpy as np, itertools
rng = np.random.default_rng(1)
def Dconnected(Adj):
    n = Adj.shape[0]; cov = (Adj @ Adj.T) > 0
    D = ~cov; np.fill_diagonal(D, False)
    seen = {0}; st = [0]
    while st:
        u = st.pop()
        for v in np.nonzero(D[u])[0]:
            if v not in seen: seen.add(v); st.append(v)
    return len(seen) == n
def rand_graph(n, m, maxdeg):
    # random bipartite graph with all degrees in 1..maxdeg (rejection)
    for _ in range(1000):
        A = np.zeros((n, m), dtype=int)
        db = rng.integers(1, maxdeg + 1, size=n)
        ok = True
        for b in range(n):
            cols = rng.choice(m, size=db[b], replace=False); A[b, cols] = 1
        if (A.sum(0) >= 1).all() and (A.sum(0) <= maxdeg).all(): return A
    return None
bad = 0; tot = 0
for m in (10, 11, 12, 15):
    for _ in range(20000):
        A = rand_graph(10, m, 3)
        if A is None: continue
        tot += 1
        if not Dconnected(A): bad += 1
print('random graphs, degrees <= 3: tested %d, D disconnected in %d' % (tot, bad))
# greedy: try to cover all pairs S x (B - S) for S = {0}, {0,1}, {0,1,2} with degrees <= 3 on both sides
for s in (1, 2, 3, 4, 5):
    best = 0
    for trial in range(300):
        A = np.zeros((10, 12), dtype=int)
        for it in range(400):
            b = int(rng.integers(10)); c = int(rng.integers(12))
            if A[b, c]: continue
            if A[b].sum() >= 3 or A[:, c].sum() >= 3: continue
            A[b, c] = 1
        cov = (A @ A.T) > 0
        best = max(best, int(cov[:s, s:].sum()))
    print('s = %d: max covered pairs across S found %d of %d needed' % (s, best, s * (10 - s)))
# dead end (3): with degrees <= 4 D can be disconnected? explicit example: S = {0}, b0 adjacent to c0..c3, each c_i also
# adjacent to 3 of the other 9 B-events (covering all 9 needs 3 C-events with 3 others each) -> degree 4 at c's
A = np.zeros((10, 10), dtype=int); A[0, :3] = 1
for i, grp in enumerate([(1, 2, 3), (4, 5, 6), (7, 8, 9)]):
    for b in grp: A[b, i] = 1
for b in range(1, 10): A[b, 3 + (b % 7)] = 1
print('degree-4 example: max deg B %d, max deg C %d, all deg >= 1: %s, D connected: %s'
      % (A.sum(1).max(), A.sum(0).max(), bool((A.sum(0) >= 1).all() and (A.sum(1) >= 1).all()), Dconnected(A)))
