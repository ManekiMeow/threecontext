"""Optional solver search for the integer certificates in route_b_rank.py.

Requires NumPy, SciPy, CVXPY and Clarabel. Writes new text files to a
specified output directory so that the shipped certificates stay intact.
Rounding can differ between solver versions. Only the integer verifier
is used for the proof.
"""
import argparse
from itertools import combinations
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy import sparse

from route_b_examples import graph8, graph16


def search(adj, path):
    vertices = sorted(adj)
    keys = [()]
    for size in (1, 2, 3):
        keys.extend(c for c in combinations(vertices, size)
                    if all(y in adj[x] for x, y in combinations(c, 2)))
    indices = {k: i for i, k in enumerate(keys)}
    moments = cp.Variable(len(keys))

    def gram(words):
        # For the two block types used below, cyclic reduction and
        # reversal identify Re tr(u* v) with the moment indexed by the
        # union of the labels. Noncliques have zero trace.
        dim = len(words)
        pairs = [tuple(sorted(set(u + v))) for u in words for v in words]
        rows = [i for i, p in enumerate(pairs) if p in indices]
        cols = [indices[pairs[i]] for i in rows]
        M = sparse.coo_matrix((np.ones(len(rows)), (rows, cols)),
                              shape=(dim * dim, len(keys)))
        return cp.reshape(M @ moments, (dim, dim), order="C")

    blocks = [gram([()] + [(x,) for x in vertices]) >> 0]
    for v in vertices:
        blocks.append(gram([(v,)] + [(x, v) for x in sorted(adj[v])]) >> 0)
    problem = cp.Problem(cp.Minimize(moments[0]),
                         [moments[1:1 + len(vertices)] == 1] + blocks)
    problem.solve(solver="CLARABEL", tol_gap_abs=1e-8, tol_gap_rel=1e-8)
    print(path, problem.status, problem.value)
    if problem.status not in {"optimal", "optimal_inaccurate"}:
        raise RuntimeError("No SDP solution")
    rows = []
    for label, block in zip(["global"] + vertices, blocks):
        eigenvalues, eigenvectors = np.linalg.eigh(block.dual_value)
        for j in np.flatnonzero(eigenvalues > 1e-5)[::-1]:
            row = eigenvectors[:, j] * np.sqrt(eigenvalues[j])
            if row[0] < 0:
                row = -row
            rows.append(label + " " + " ".join(str(round(x * 1e6)) for x in row))
    path.write_text("\n".join(rows) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    folder = parser.parse_args().output
    folder.mkdir(parents=True, exist_ok=True)
    search(graph8()[0], folder / "route_b_rank8.txt")
    search(graph16()[0], folder / "route_b_rank16.txt")
