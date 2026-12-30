"""Optional search for the sharp Route B certificates.

Requires CVXPY with Clarabel, NetworkX, SciPy, NumPy and SymPy.
Supply an unused output directory. The integer checker in route_b_exact
is sufficient to verify the shipped files without solver dependencies.
"""

import argparse
from itertools import combinations, product
import json
from math import gcd
from pathlib import Path

import cvxpy as cp
import networkx as nx
import numpy as np
from scipy import linalg, sparse
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from route_b_examples import graph8, graph16
from route_b_exact import check_gram, check_colours


def optimal_classes(vertices, cliques, ratio):
    # Find the union of the supports of optimal fractional colourings.
    # An uncovered class of positive weight can be found by maximizing
    # their total weight. This step only suggests kernel vectors.
    m = len(cliques)
    A = np.array([[int(v in T) for T in cliques] for v in vertices] + [[1] * m])
    b = [1] * len(vertices) + [ratio]
    active = np.ones(m)
    while True:
        res = linprog(-active, A_eq=A, b_eq=b)
        if not res.success:
            raise RuntimeError(res.message)
        if res.fun >= -1.0e-7:
            break
        old = active.sum()
        active[res.x > 1.0e-7] = 0
        assert active.sum() < old
    return [t for t, z in zip(cliques, active) if z == 0]


def initial_blocks(adj, classes):
    vertices = sorted(adj)
    keys = [()]
    for size in (1, 2, 3):
        keys.extend(
            c
            for c in combinations(vertices, size)
            if all(y in adj[x] for x, y in combinations(c, 2))
        )
    ids = {c: i for i, c in enumerate(keys)}

    def block(labels, terms, sets, name):
        words = [()] + [(v,) for v in labels]
        n = len(words)
        r, c, s = [], [], []
        for k, (u, v) in enumerate(product(words, repeat=2)):
            for root, wt in terms:
                p = tuple(sorted(set(u + v + root)))
                if p in ids:
                    r.append(k)
                    c.append(ids[p])
                    s.append(wt)
        A = sparse.csr_matrix((s, (r, c)), shape=(n * n, len(ids)))
        indicators = [[1] + [int(v in T) for v in labels] for T in sets]
        null = sp.Matrix(indicators).nullspace() if indicators else sp.eye(n).columnspace()
        B = np.array([list(x) for x in null], dtype=float)
        return name, A, B

    blocks = [block(vertices, [((), 1)], classes, "global")]
    for v in vertices:
        blocks.append(block(sorted(adj[v]), [((v,), 1)], [T for T in classes if v in T], v))
    cliques = sorted(
        sorted(x) for x in nx.find_cliques(nx.complement(nx.Graph(adj))) if len(x) == 8
    )
    for C in cliques:
        blocks.append(
            block(
                sorted(set(vertices) - set(C)),
                [((), 1)] + [((v,), -1) for v in C],
                [T for T in classes if T.isdisjoint(C)],
                " ".join(C),
            )
        )
    return [b for b in blocks if len(b[2])]


def system(blocks, target):
    # Each entry of Z gives one column of the linear combination.
    columns = []
    for name, A, B in blocks:
        scale = np.where(np.all(np.abs(B - np.rint(B)) < 1.0e-6, axis=1), 1, 12)
        B *= scale[:, None]
        assert np.max(abs(B - np.rint(B))) < 1.0e-7
        B[:] = np.rint(B)
        for i in range(len(B)):
            for j in range(i + 1):
                row = np.outer(B[i], B[j]).ravel() @ A
                columns.append(row * (1 if i == j else 2))
    P = np.array(columns).T
    P = np.vstack((P[0], P[1:33].sum(axis=0), P[33:]))
    q = np.zeros(len(P))
    q[0] = 3
    q[1] = -target
    return P, q


def solve(blocks, P, q):
    # Look for a positive eigenvalue margin on the chosen subspaces.
    rank = np.linalg.matrix_rank(P, tol=1.0e-7)
    keep = linalg.qr(P.T, pivoting=True, mode="economic")[2][:rank]
    tau = cp.Variable()
    vs, cons = [], []
    for _, _, B in blocks:
        n = len(B)
        z = cp.Variable((n, n), symmetric=True)
        vs.append(z[np.tril_indices(n)])
        cons.append(z >> tau * np.eye(n))
    vec = cp.hstack(vs)
    cons.append(sparse.csr_matrix(P[keep]) @ vec == q[keep])
    problem = cp.Problem(cp.Maximize(tau), cons)
    problem.solve(solver="CLARABEL", tol_gap_abs=1e-8, tol_gap_rel=1e-8, max_iter=70)
    if vec.value is None:
        raise RuntimeError(problem.status)
    params = vec.value.copy()
    params += np.linalg.lstsq(P, q - P @ params, rcond=1e-10)[0]
    return params


def unpack(blocks, vals):
    k = 0
    for name, A, B in blocks:
        Z = np.empty((len(B), len(B)), dtype=object)
        for i in range(len(B)):
            for j in range(i + 1):
                Z[i, j] = Z[j, i] = vals[k]
                k += 1
        yield name, A, B, Z
    assert k == len(vals)


def restrict(blocks, params):
    # For graph8, remove additional null directions and pick a simple
    # integer basis for the suggested image of each dual block.
    reduced = []
    for name, A, B, Z in unpack(blocks, params):
        w, v = np.linalg.eigh(Z.astype(float))
        rows = v[:, w > 1.0e-6].T
        if not len(rows):
            continue
        piv = linalg.qr(rows, pivoting=True, mode="economic")[2][: len(rows)]
        mat = np.linalg.solve(rows[:, piv], rows)
        reduced.append((name, A, np.rint(mat) @ B))
    return reduced


def round_exact(adj, target, blocks, P, q, params):
    # Round free entries and solve for pivot entries in exact arithmetic.
    augmented = np.column_stack((P, q)).astype(int)
    matrix = DomainMatrix.from_list(augmented.tolist(), sp.ZZ).to_sparse()
    rref, den, pivots = matrix.rref_den()
    den = int(den)
    assert max(pivots) < len(params)
    for K in (10**6, 10**8, 10**10):
        vals = [int(round(x * K)) * den for x in params]
        for j in pivots:
            vals[j] = 0
        temp = [0] * len(pivots)
        for (i, j), v in rref.to_dok().items():
            temp[i] += int(v) * (K if j == len(params) else -(vals[j] // den))
        for i, j in enumerate(pivots):
            vals[j] = temp[i]
        scale = K * den
        factor = gcd(scale, *vals) * (1 if scale > 0 else -1)
        scale //= factor
        vals = [v // factor for v in vals]
        result = [
            [name, B.astype(int).tolist(), Z.tolist()] for name, A, B, Z in unpack(blocks, vals)
        ]
        try:
            assert check_gram(adj, result) == (3 * scale, -target * scale)
        except AssertionError:
            continue
        return dict(scale=scale, blocks=result)
    raise RuntimeError("No verified rounding found")


def search(d):
    adj = (graph8 if d == 8 else graph16)()[0]
    target = 28 if d == 8 else 27
    cliques = [set(x) for x in nx.enumerate_all_cliques(nx.Graph(adj))]
    classes = optimal_classes(sorted(adj), cliques, target / 3)
    blocks = initial_blocks(adj, classes)
    P, q = system(blocks, target)
    params = solve(blocks, P, q)
    if d == 8:
        blocks = restrict(blocks, params)
        P, q = system(blocks, target)
        params = solve(blocks, P, q)
    data = round_exact(adj, target, blocks, P, q, params)
    if d == 8:
        # Two and three copies suffice along with the given one-copy partition.
        A = np.array([[int(v in T) for T in cliques] for v in sorted(adj)])
        for r in (2, 3):
            sol = milp(
                c=np.ones(len(cliques)),
                integrality=1,
                bounds=Bounds(0, r),
                constraints=LinearConstraint(A, r, r),
            )
            groups = [sorted(C) for C, k in zip(cliques, sol.x) for _ in range(round(k))]
            check_colours(adj, groups, r, (28 * r + 2) // 3)
            data[f"colours{r}"] = groups
    return data


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    folder = parser.parse_args().output
    folder.mkdir(parents=True, exist_ok=False)
    for d in (8, 16):
        data = search(d)
        print(d, len(data["blocks"]), "blocks verified", flush=True)
        (folder / f"route_b_exact{d}.json").write_text(json.dumps(data) + "\n")
