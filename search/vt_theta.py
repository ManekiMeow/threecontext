"""Vertex-transitive graphs with 30 and 33 vertices: none is a three-context GHZ graph (numerical SDP).

Input: the output of search/vt_enumerate.g, which lists every triangle-free vertex-transitive graph of the given
order and degree range (as a union of orbital classes of each transitive group, so non-Cayley graphs are included).
For every distinct labelled graph this script tests 3-colourability by backtracking and solves the Lovasz program
for theta(Hbar).  A three-context GHZ graph needs theta(Hbar) = 3 and a proper 3-colouring.

  NV=30 DMIN=2 DMAX=10 OUT=vt30.txt gap -q search/vt_enumerate.g
  OMP_NUM_THREADS=1 python3 search/vt_theta.py vt30.txt 30 4        (4 processes, about 13 minutes)
  NV=33 DMIN=2 DMAX=11 OUT=vt33.txt gap -q search/vt_enumerate.g
  OMP_NUM_THREADS=1 python3 search/vt_theta.py vt33.txt 33 4

Degrees above n/3 are impossible for a vertex-transitive GHZ graph (neighbourhoods are independent and alpha = n/3).
Results (search/vt_theta.log): the largest theta(Hbar) is 2.8451 for n = 30 and 2.8355 for n = 33, both on graphs
that are not 3-colourable; among 3-colourable graphs the largest values are 2.8067 and 2.5542."""
import sys, ast, collections
from multiprocessing import Pool
import numpy as np, cvxpy as cp

def read(path, n):
    graphs = {}
    for line in open(path):
        idx, size, rest = line.split(' ', 2)
        adj = ast.literal_eval(rest.replace(' ', ''))
        E = frozenset((i, j - 1) for i in range(n) for j in adj[i] if i < j - 1)
        graphs[E] = (int(idx), int(size))
    return graphs

def three_colourable(A):
    n = len(A)
    nb = [np.flatnonzero(A[i]).tolist() for i in range(n)]
    col = [-1] * n
    col[0] = 0; col[nb[0][0]] = 1
    def pick():
        best, bs = -1, -1
        for v in range(n):
            if col[v] < 0:
                s = len({col[u] for u in nb[v] if col[u] >= 0})
                if s > bs: best, bs = v, s
        return best
    def rec():
        v = pick()
        if v < 0: return True
        used = {col[u] for u in nb[v] if col[u] >= 0}
        for c in range(3):
            if c not in used:
                col[v] = c
                if rec(): return True
                col[v] = -1
        return False
    return rec()

def theta_bar(A):
    n = len(A)
    X = cp.Variable((n, n), symmetric=True)
    p = cp.Problem(cp.Maximize(cp.sum(X)), [X >> 0, cp.trace(X) == 1, cp.multiply(1 - A - np.eye(n, dtype=int), X) == 0])
    p.solve(solver=cp.CLARABEL)
    return p.value

def work(item):
    E, g, n = item
    A = np.zeros((n, n), dtype=int)
    for i, j in E: A[i, j] = A[j, i] = 1
    assert (A.sum(1) == A[0].sum()).all() and np.trace(A @ A @ A) == 0
    return (theta_bar(A), three_colourable(A), int(A[0].sum()))

if __name__ == '__main__':
    path, n, procs = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    graphs = read(path, n)
    with Pool(procs) as pool:
        res = pool.map(work, [(E, g, n) for E, g in graphs.items()], chunksize=50)
    print(f'n = {n}: {len(res)} distinct labelled triangle-free vertex-transitive graphs, '
          f'{sum(r[1] for r in res)} of them 3-colourable')
    print(f'  largest theta(Hbar): {max(r[0] for r in res):.6f}')
    print(f'  largest theta(Hbar) among 3-colourable graphs: {max(r[0] for r in res if r[1]):.6f}')
    for k in sorted({r[2] for r in res}):
        sub = [r for r in res if r[2] == k]
        c3 = [r[0] for r in sub if r[1]]
        print(f'  degree {k:2d}: {len(sub):6d} graphs, max theta {max(r[0] for r in sub):.4f}, 3-colourable {len(c3):6d}, max theta {max(c3, default=0):.4f}')
