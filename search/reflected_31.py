"""Exact duals for the five structural cases of a four-cycle-free
31-edge pair of degree sequences (3^9,4). The conic solver only proposes
integer test matrices. Checked using NumPy, SciPy and Clarabel.
"""
from collections import Counter
from itertools import combinations, permutations
from math import sqrt

import clarabel
import numpy as np
from scipy import sparse

def cycle(n):
    return {(i, j) for i in range(n) for j in (i, (i+1) % n)}


def theta(lengths):
    # Three paths from left 0 to right 0.
    edges = set()
    k = 1
    for length in lengths:
        i = 0
        for _ in range((length-1)//2):
            edges.update([(i,k), (k,k)])
            i = k
            k += 1
        edges.add((i,0))
    return edges


def finish(residual, L, R, adjacent):
    rows = [set() for _ in range(10)]
    outer = 4 if adjacent else 5
    for i in range(1-adjacent, outer):
        rows[0].add(i)
        rows[i].add(0)
    for i,j in residual:
        rows[outer+i].add(outer+j)
    for k,(left,right) in enumerate(zip(L, R, strict=True),1):
        for i in left:
            rows[outer+i].add(k)
        for j in right:
            rows[k].add(outer+j)
        if len(left)==1:
            rows[k].add(k)
    return rows


def templates():
    # Adjacent roots.
    diameter = [(i,i+3) for i in range(3)]
    def one(j):
        return [((j+x)%6,(j+y)%6) for x,y in [(0,3),(1,5),(2,4)]]
    for L,R in [(diameter,diameter),(diameter,one(0))]+[(one(0),one(j)) for j in range(3)]:
        yield 'C12',finish(cycle(6), L, R, True)
    two_tri = cycle(3) | {(i+3,j+3) for i,j in cycle(3)}
    for perm in permutations(range(3)):
        R = [(i,3+j) for i,j in enumerate(perm)]
        yield '2C6',finish(two_tri, diameter, R, True)

    # Nonadjacent roots.
    def match(edges, left=(), right=()):
        a = sorted(set(range(5)) - set(left or [0]))
        b = sorted(set(range(5)) - set(right or [0]))
        for perm in permutations(b):
            if any((i,j) in edges for i,j in zip(a,perm)):
                continue
            L = [(i,) for i in a] + ([left] if left else [])
            R = [(j,) for j in perm] + ([right] if right else [])
            yield finish(edges,L,R,False)
    for j in range(5):
        for rows in match(cycle(5),(0,2),(j,(j+2)%5)):
            yield 'C10',rows
    for lengths in [(1,5,5),(3,3,5)]:
        for rows in match(theta(lengths)):
            yield 'theta'+''.join(map(str,lengths)),rows



def bases(rows):
    # Vectors (i,j,s) encode e_i + s e_j.
    yield [(i,b,-1) for b in (0,10) for i in range(b+1,b+10)]
    # Nonempty maximal zero rectangles with both sides nonempty.
    right = {frozenset(range(10))}
    for R in rows:
        right |= {V-R for V in right}
    for V in sorted(tuple(sorted(v)) for v in right if v):
        U = [i for i,R in enumerate(rows) if R.isdisjoint(V)]
        if U:
            yield [(i,U[0],-1) for i in U[1:]] + [(j+10,U[0],1) for j in V]


def propose(rows):
    # Try D with diagonal zero, D_ab=-1 on every incidence, and
    # (D-I) positive semidefinite on all the specified subspaces.
    edges = {(i,j+10) for i,R in enumerate(rows) for j in R}
    free = (p for p in combinations(range(20),2) if p not in edges)
    index = {p:k for k,p in enumerate(free)}
    ii, jj, val, rhs, cones = [], [], [], [], []
    for basis in bases(rows):
        cones.append(clarabel.PSDTriangleConeT(len(basis)))
        for j,(u,v,x) in enumerate(basis):
            for i,(l,r,y) in enumerate(basis[:j+1]):
                w = 1 if i == j else sqrt(2)
                b = 0
                for p,q,c in [(u,l,1),(u,r,y),(v,l,x),(v,r,x*y)]:
                    pair = min(p,q), max(p,q)
                    if p == q or pair in edges:
                        b -= w*c
                    else:
                        ii.append(len(rhs))
                        jj.append(index[pair])
                        val.append(-w*c)
                rhs.append(b)
    n = len(index)
    mat = sparse.csc_matrix((val,(ii,jj)), shape=(len(rhs),n))
    cfg = clarabel.DefaultSettings()
    cfg.verbose = False
    cfg.max_threads = 1
    sol = clarabel.DefaultSolver(sparse.csc_matrix((n,n)), np.zeros(n),
                                  mat, np.array(rhs), cones, cfg).solve()
    D = [[0]*20 for _ in range(20)]
    for i,j in edges:
        D[i][j] = D[j][i] = -20
    for (i,j),k in index.items():
        D[i][j] = D[j][i] = round(20*sol.x[k])
    return D


def divide(n, d):
    q, rem = divmod(n, d)
    if rem:
        raise ArithmeticError("non-exact Bareiss division")
    return q


def verify(rows, D):
    if (len(D) != 20 or D != list(map(list,zip(*D))) or
            not all(type(v) is int for row in D for v in row)):
        raise ValueError("expected a symmetric integer matrix")
    if any(D[i][i] for i in range(20)) or any(
            D[i][j+10] != -20 for i,R in enumerate(rows) for j in R):
        raise ValueError("incorrect diagonal or edge coefficient")
    for basis in bases(rows):
        M = [[D[i][k]+s*D[j][k]+t*D[i][l]+s*t*D[j][l]
              for k,l,t in basis] for i,j,s in basis]
        # Leading principal minors by fraction-free elimination.
        last = 1
        while M:
            pivot = M[0][0]
            if pivot <= 0:
                raise ValueError("matrix is not positive definite")
            M = [[divide(pivot*x-r[0]*y, last) for x,y in zip(r[1:],M[0][1:])]
                 for r in M[1:]]
            last = pivot


if __name__ == '__main__':
    cases = Counter()
    for name, rows in templates():
        if (sorted(map(len,rows)) != [3]*9+[4] or
                sorted(sum(j in R for R in rows) for j in range(10)) != [3]*9+[4] or
                any(len(R&S)>1 for R,S in combinations(rows,2))):
            raise ValueError("invalid template")
        verify(rows, propose(rows))
        cases[name] += 1
    if cases != dict(C12=5, **{'2C6':6}, C10=8, theta155=5, theta335=6):
        raise ValueError("wrong number of cases")
    print("Integer separators verified:", dict(cases))
