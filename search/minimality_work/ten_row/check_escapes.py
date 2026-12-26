"""Thirty-event supports that pass the fixed formula (2) of exclusions/22-ten-row-bound.md (branch research/ghz-pair-reflection).

Each line of escapes.txt lists the edges of a triangle-free 10+10+10 graph, contexts 0-9, 10-19, 20-29.  For each graph this script
checks in exact arithmetic (a) which of the necessary conditions listed in `violated` fail and (b) the sign of the right side of (3) for
the fixed matrix (2).  A right side >= 0 means that the fixed formula does not exclude the graph.  This says nothing about realizability:
full.cpp (floating point) finds a different matrix excluding every one of them.      python3 check_escapes.py
"""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path


def read(line):
    t = list(map(int, line.split())); E = [set() for _ in range(30)]
    for a, b in zip(t[::2], t[1::2]):
        E[a].add(b); E[b].add(a)
    return E


def violated(E):
    s = {(v, k): {w for w in E[v] if w//10 == k} for v in range(30) for k in range(3) if k != v//10}; bad = []
    if any(E[a] & E[b] for a in range(30) for b in E[a]): bad.append('triangle')
    if min(map(len, s.values())) < 1: bad.append('no neighbour in a context')
    if max(map(len, s.values())) > 7: bad.append('3.116p')
    if max(map(len, E)) > 9: bad.append('3.93m')
    if sum(len(x) == 1 for x in s.values()) > 1: bad.append('3.116ad')
    if sum(sorted(len(s[v, k]) for k in range(3) if k != v//10) == [2, 7] for v in range(30)) > 1: bad.append('3.93ai')
    for a in range(3):
        I = range(10*a, 10*a+10)
        if sum(all(len(s[v, k]) >= 3 for k in range(3) if k != a) for v in I) < 5: bad.append('3.93an')
        for k in {0, 1, 2} - {a}:
            if sum(len(s[v, k]) <= 2 for v in I) > 3 or sum(len(s[v, k]) for v in I) < 28: bad.append('3.93aj')
            if max(len(s[v, k]) for v in I) < 4: bad.append('3.22e')
            if any(len(set().union(*(s[v, k] for v in T))) <= m for m in range(2, 9) for T in combinations(I, m)): bad.append('3.93k,l,n')
    return bad


def solve(A):
    """A b = 1 by elimination; None if singular."""
    m = len(A); R = [list(r) + [F(1)] for r in A]
    for i in range(m):
        p = next((j for j in range(i, m) if R[j][i]), None)
        if p is None: return None
        R[i], R[p] = R[p], R[i]; R[i] = [x/R[i][i] for x in R[i]]
        for j in range(m):
            if j != i and R[j][i]: R[j] = [x - R[j][i]*y for x, y in zip(R[j], R[i])]
    return [r[-1] for r in R]


def right_side(E):
    z = [F(0)]*30
    for a in range(3):
        I = range(10*a, 10*a+10); O = [v for v in range(30) if v//10 != a]; S = {v: sorted(w for w in E[v] if w//10 == a) for v in O}
        W = {(i, j): sum((F(1, len(S[v])) for v in E[i] & E[j]), F(0)) for i in I for j in I}
        M = {(i, j): W[i, j] + (3 - W[j, j])/5 + (F(10 - len(E[j]), 4) if i == j else 0) for i in I for j in I}
        for j in I: z[j] += sum(M[i, j]**2 for i in I)
        for v in O:
            b = solve([[M[i, j] for i in S[v]] for j in S[v]])
            if b: z[v] -= 1/sum(x*x for x in b)
    return sum(sum(z[10*a:10*a+10]) - min(z[10*a:10*a+10]) for a in range(3))/9


if __name__ == '__main__':
    G = [read(l) for l in Path(__file__).with_name('escapes.txt').read_text().splitlines()]; ok = []
    for i, E in enumerate(G):
        b, r = violated(E), right_side(E)
        print(i, 'edges', sum(map(len, E))//2, 'right side of (3)', f'{float(r):+.4f}', 'violates ' + ', '.join(sorted(set(b))) if b else 'meets all listed conditions')
        if not b and r >= 0: ok.append(i)
    print(len(ok), 'graphs meet all listed conditions and pass the fixed formula')
