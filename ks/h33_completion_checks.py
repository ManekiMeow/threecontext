"""Exact finite checks for the H33 completion arguments in RESULTS.md §§5.15–5.18.

Run from any directory. The graph and algebraic checks use no overlap tolerance.
The final diagnostic reports overlap margins in the stored floating-point designs.
"""
from collections import Counter
from itertools import combinations
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp


ROOT = Path(__file__).resolve().parents[1]


def check_original_selections(graph, points, b_lines, c_lines):
    """Enumerate orthogonal original-ray sets of Born weight one in the saved graph."""
    line_graph = graph.subgraph(b_lines | c_lines)
    classes = list(nx.connected_components(line_graph))
    assert len(classes) == 4 and all(len(component) == 6 for component in classes)
    expected = {frozenset(points)}
    switches = {frozenset()}
    for component in classes:
        switches = {prev | (component & side) for prev in switches for side in (b_lines, c_lines)}
    for b, c in line_graph.edges:
        assert all({b, c} & selection for selection in switches)
    expected.update(switches)
    # Strictly positive weights make every saturated orthogonal set maximal.
    found = set()
    for clique in nx.find_cliques(nx.complement(graph)):
        weight = sum(4 if v in points else 3 for v in clique)
        assert weight <= 36
        if weight == 36:
            found.add(frozenset(clique))
    assert found == expected and len(found) == 17 and line_graph.number_of_edges() == 24
    print("Saturated original-ray sets: 1 point context, 16 line selections; 24 parallel pairs.")


def check_context_spans(graph, points, b_lines, c_lines):
    for side in (b_lines, c_lines):
        incidence = sp.Matrix([[int(graph.has_edge(p, b)) for b in sorted(side)] for p in sorted(points)])
        assert incidence * incidence.T == 3 * sp.eye(9) + sp.ones(9)
        assert incidence * incidence.T * sp.ones(9, 1) == 12 * sp.ones(9, 1)
    for first, second in combinations((points, b_lines, c_lines), 2):
        edges = sum(graph.has_edge(v, w) for v in first for w in second)
        squared_overlap = sp.Rational(1, 4 if first == b_lines else 12)
        # tr((I-P)(I-Q)) in the minimal realization; in dimension D it increases by D-20.
        assert 20 - len(first) - len(second) + edges * squared_overlap == 2


def check_triple_equations(graph, points, b_lines):
    """Test the compressed twelve-line equations with the nonzero right side scaled to 1."""
    lines = {frozenset(points.intersection(graph[b])) for b in b_lines}
    feasible = set()
    for triple in combinations(sorted(points), 3):
        triple = frozenset(triple)
        disjoint = sorted((line for line in lines if not triple & line), key=sorted)
        matrix = sp.Matrix([[int(p in line) for line in disjoint] for p in sorted(points - triple)])
        target = sp.ones(6, 1)
        if matrix.rank() == matrix.row_join(target).rank():
            assert len(disjoint) == matrix.rank() == 2
            assert matrix * sp.ones(2, 1) == target
            feasible.add(triple)
    assert feasible == lines and len(lines) == 12
    print("Nine-neighbour equations: exactly 12 of 84 triples feasible; both parallel coefficients forced.")


def check_split_example(graph, points, b_lines, c_lines):
    """Exact Gram for the local (9,12,36) construction, with each B-ray scaled by sqrt(3)."""
    labels = sorted(points) + sorted(b_lines) + [c for c in sorted(c_lines) for _ in range(3)]
    gram = sp.diag(*(3 if v in b_lines else 1 for v in labels))
    for i, j in combinations(range(len(labels)), 2):
        v, w = labels[i], labels[j]
        if graph.has_edge(v, w):
            gram[i, j] = gram[j, i] = sp.Rational(1, 6 if v in points and w in c_lines else 2)
            assert gram[i, j] ** 2 / (gram[i, i] * gram[j, j]) <= sp.Rational(1, 9)
    # The normalized point sum is psi. Its probabilities are constant within each context.
    state_overlaps = gram[:, :9] * sp.ones(9, 1) / 3
    for j, v in enumerate(labels):
        size = 9 if v in points else 12 if v in b_lines else 36
        assert state_overlaps[j] ** 2 / gram[j, j] == sp.Rational(1, size)
    assert gram.to_DM().rank() == 44
    print("Local split construction: (9,12,36), rank 44, all cross overlaps at most 1/3.")


def check_class_geometry():
    cross = (sp.ones(3) - sp.eye(3)) / 2
    gram = sp.BlockMatrix([[sp.eye(3), cross], [cross, sp.eye(3)]]).as_explicit()
    assert gram.rank() == 5
    # In the six-line coordinates, u is the sum of the first three rays divided by sqrt(3).
    u_overlaps = gram[:, :3] * sp.ones(3, 1) / sp.sqrt(3)
    for offset in range(3):
        others = [j for j in range(6) if j % 3 != offset]
        subgram = gram.extract(others, others)
        assert subgram.eigenvals() == {sp.Rational(1, 2): 2, sp.Rational(3, 2): 2}
        v = u_overlaps.extract(others, [0])
        assert 1 - (v.T * subgram.inv() * v)[0] == sp.Rational(1, 9)
    # Check the anticommutator of the line projectors in ray coordinates.
    # L and M act on syntheses of coefficient vectors by selecting rows of the Gram matrix.
    line_b = sp.diag(1, 1, 1, 0, 0, 0) * gram
    line_c = sp.diag(0, 0, 0, 1, 1, 1) * gram
    spectrum = (line_b * line_c + line_c * line_b).eigenvals()
    # The coefficient space includes the one-dimensional kernel of the six-ray synthesis.
    assert spectrum == {2: 1, sp.Rational(3, 4): 2, -sp.Rational(1, 4): 2, 0: 1}

    # In each Fourier block original line components are nonzero phase multiples of e and f.
    # Integer-scaled versions of the six directions from ks/h33model.py suffice here.
    t = sp.sqrt(3)
    chi, eps = sp.Matrix([1, 0]), sp.Matrix([0, 1])
    e, f = sp.Matrix([1, t]), sp.Matrix([1, -t])
    beta, gamma = sp.Matrix([t, -1]), sp.Matrix([t, 1])
    assert beta.dot(e) == gamma.dot(f) == 0
    assert sp.Matrix.hstack(beta, gamma).rank() == 2
    for v, w in [(eps, f), (eps, e), (eps, beta), (eps, gamma), (beta, f),
                 (gamma, e), (beta, gamma), (chi, beta), (chi, gamma)]:
        assert v.dot(w) != 0
    print("Exact Gram checks passed for the class projection, trace bound and block-pure completion.")


def report_stored_margins():
    for name in ("H33_alt.npz", "H33_alt_balanced.npz"):
        with np.load(ROOT / "H33" / name) as data:
            bases, sizes = data["bases"], data["n_events"]
        margins = []
        for i, j in combinations(range(3), 2):
            overlaps = np.abs(bases[i] @ bases[j].conj().T)
            margins.extend(overlaps[sizes[i]:, :].ravel())
            margins.extend(overlaps[:sizes[i], sizes[j]:].ravel())
        print(f"{name}: minimum added-ray cross overlap {min(margins):.9f} (floating point).")


if __name__ == "__main__":
    graph = nx.read_graph6(ROOT / "search" / "h33.g6")
    assert Counter(dict(graph.degree()).values()) == {8: 9, 5: 24}
    points, b_lines, c_lines = (set(range(9)), set(range(9, 21)), set(range(21, 33)))
    check_original_selections(graph, points, b_lines, c_lines)
    check_context_spans(graph, points, b_lines, c_lines)
    check_triple_equations(graph, points, b_lines)
    check_split_example(graph, points, b_lines, c_lines)
    check_class_geometry()
    report_stored_margins()
