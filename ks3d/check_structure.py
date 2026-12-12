"""Reproduce fixed examples and certificates from the 3D KS research notes."""

import json
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import lcm
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.optimize import linprog
from pysat.solvers import Glucose4
from sympy import I, Matrix, Rational, conjugate, expand, sqrt

from rays import canon, cross, dot, integer_rays, structure


HERE = Path(__file__).resolve().parent


def check_plane_bounds():
    # Only the scalar bounds on numbers of pairs and bases, no graph generation.
    failure = [0, 0, 0, Fraction(1, 8), Fraction(3, 16), Fraction(9, 32), Fraction(27, 64)]
    exceptional = set()
    for bases in range(10):
        pair_budget = (29 - 3 * bases) // 2
        for a in range(1, pair_budget // 3 + 1):
            for b in range(a, (pair_budget - a) // 2 + 1):
                requests = min(a, 3) + min(b, 3)
                if bases * failure[requests] >= 1:
                    exceptional.add((bases, a, b))
    assert exceptional == {(3, 3, 3), (4, 2, 3)}


def check_quadrant_endpoint(rays, edges, bases):
    """Replay the four attempted extensions in section 17 at the sharp example."""
    high, low, last = set(), set(), set()
    u, v = 4, -1
    missing = (2, 1, -1)
    for _ in range(4):
        chosen = set()
        for i, (a, b, c) in enumerate(rays):
            first, second = u*a + v*b, u*b - v*a
            assert first*second or (a == b == 0)
            if first*second > 0 and c*first >= 0:
                chosen.add(i)
        assert not any(set(e) <= chosen for e in edges)
        assert sum(not chosen.intersection(t) for t in bases) == 1
        chosen.add(rays.index(canon(missing)))
        (conflict,) = [set(e) for e in edges if set(e) <= chosen]
        (blocker,) = conflict - {rays.index(canon(missing))}
        a, b, c = rays[blocker]
        assert a*a + b*b == 1 and c*c == 4
        mate = rays.index(canon((2*a, 2*b, -c//2)))
        chosen.remove(blocker)
        chosen.add(mate)
        assert all(len(chosen.intersection(t)) == 1 for t in bases)
        (conflict,) = [set(e) for e in edges if set(e) <= chosen]
        (residual,) = conflict - {mate}
        high.add(blocker)
        low.add(mate)
        last.add(residual)
        u, v = -v, u
        missing = (-missing[1], missing[0], missing[2])
    assert len(high | low | last) == 12
    core = {i for i, (a, b, c) in enumerate(rays) if not c or (not a and not b)}
    for t in bases:
        if all(rays[i][2] for i in t):
            core.update(t)
    assert set(range(31)) - core == high | low | last


def check_conway_kochen():
    rays = list(map(tuple, json.loads((HERE / "found_sets.json").read_text())["min_height2"]))
    corners = [u for u in rays if all(abs(a) == 1 for a in u)]
    assert len(corners) == 4
    expected_leaves = set()
    for u in corners:
        for heavy in (2, 1 if u[1] == u[0] else 0):
            leaf = list(u)
            leaf[heavy] *= -2
            expected_leaves.add(canon(leaf))
    assert expected_leaves == {u for u in rays if all(u) and max(map(abs, u)) == 2}
    plane = [u for u in rays if u[2] == 0 and max(map(abs, u)) == 2]
    assert set(plane) == {(1, -2, 0), (2, 1, 0)}

    edges, bases = structure(rays)
    check_quadrant_endpoint(rays, edges, bases)
    graph = nx.Graph(edges)
    check_mixed_forest(graph)
    axes = tuple(i for i, u in enumerate(rays) if sum(x != 0 for x in u) == 1)
    assert axes in bases
    planes = set().union(*(graph[v] for v in axes)) - set(axes)
    mixed = [b for b in bases if not set(b).intersection(axes) and len(planes.intersection(b)) == 1]
    assert len(mixed) == 8
    assert sorted(sum(v in b for b in bases) - 1 for v in axes) == [2, 3, 3]
    counts_at_rays = {}
    for x in graph:
        free = [b for b in bases if set(graph[x]).isdisjoint(b)]
        counts_at_rays[x] = len(free)
        if len(free) == 4:
            assert len(set().union(*free)) == 12
            poles = Counter(p for b in free for v in b for p in set(graph[x]).intersection(graph[v]))
            assert sorted(poles.values()) == [2] * 6
            assert all(len(set(graph[p]).intersection(poles)) == 1 for p in poles)
    assert min(counts_at_rays.values()) == 4
    x = rays.index((0, 0, 1))
    free = [b for b in bases if set(graph[x]).isdisjoint(b)]
    assert len(free) == 4
    for b in free:
        turned = {canon((-rays[v][1], rays[v][0], rays[v][2])) for v in b}
        assert any(turned == {rays[v] for v in other} for other in free)
        assert sorted(Fraction(rays[v][2]**2, dot(rays[v], rays[v])) for v in b) == [
            Fraction(1, 6), Fraction(1, 3), Fraction(1, 2)]

    # Each certificate is a sequence of uniquely determined common perpendiculars.
    core = {i for i, ray in enumerate(rays) if max(map(abs, ray)) == 1}
    assert len(core) == 13
    counts = Counter()
    for removed in graph:
        known = core - {removed}
        pending = set(graph) - known - {removed}
        while pending:
            determined = {v for v in pending if len(known.intersection(graph[v])) >= 2}
            assert determined, (removed, pending)
            known.update(determined)
            pending -= determined

        # Collect explicit deletion colourings. Their intersection bounds the
        # number of forced ones on every subset of this deletion.
        clauses = [[-u-1, -v-1] for u, v in edges if removed not in (u, v)]
        clauses.extend([v+1 for v in t] for t in bases if removed not in t)
        with Glucose4(bootstrap_with=clauses) as solver:
            assert solver.solve()
            common = set(graph) - {removed}
            for v in sorted(common):
                if v not in common or not solver.solve(assumptions=[-v-1]):
                    continue
                chosen = {k-1 for k in solver.get_model() if k > 0} - {removed}
                assert all(u not in chosen or v not in chosen for u, v in edges)
                assert all(len(chosen.intersection(t)) == 1 for t in bases if removed not in t)
                common.intersection_update(chosen)
            assert len(common) <= 1
            counts[len(common)] += 1
    assert counts == {0: 19, 1: 12}


def check_quarter_turns(axis):
    """Verify that a shape misses all the exceptional equations in Theorem 13.1."""
    x = Matrix(axis) / sqrt(dot(axis, axis))
    odds = [t**2 / (1 - t**2) for t in x]
    assert max(odds) < 1 and all(a*b != Rational(1, 2) for a, b in combinations(odds, 2))
    groups = []
    for i in range(3):
        copies = [Matrix.eye(3)[:, i]]
        for _ in range(3):
            v = copies[-1]
            copies.append((x.cross(v) + x.dot(v)*x).applyfunc(expand))
        groups.append(copies)

    for i, step in product(range(3), range(1, 4)):
        u, v = groups[i][0], groups[(i+1) % 3][step]
        y = u.cross(v).applyfunc(expand)
        mate = (x*y.dot(y) - y*x.dot(y)).applyfunc(expand)
        assert expand(2*x.dot(y)**2 - y.dot(y)).is_zero is False
        for w in groups[(i+2) % 3]:
            assert expand(y.dot(w)).is_zero is False
            assert expand(mate.dot(w)).is_zero is False


def check_mixed_forest(graph):
    for basis in nx.enumerate_all_cliques(graph):
        if len(basis) > 3:
            break
        if len(basis) != 3:
            continue
        near = set().union(*(graph[v] for v in basis)) - set(basis)
        far = set(graph) - set(basis) - near
        mixed = nx.empty_graph(far)
        for pole in near:
            (label,) = set(basis).intersection(graph[pole])
            for u, v in graph.subgraph(far.intersection(graph[pole])).edges:
                mixed.add_edge(u, v, label=label)
        if far:
            assert nx.is_forest(mixed)
            for x in far:
                assert len({mixed[x][v]["label"] for v in mixed[x]}) == mixed.degree(x)
        if len(graph) <= 32 and not mixed.number_of_edges():
            assert any(not graph.has_edge(u, v)
                       for x in far for u, v in combinations(far.intersection(graph[x]), 2))


def quarter_turn_seed():
    """The 25-ray construction of Proposition 13.3, ordered as in the proof."""
    x = Matrix([0, 0, 1])
    lines = [Matrix([1, 0, 0]), Matrix([-1, 1, 0]) / sqrt(2),
             Matrix([-5, -11, 0]) / sqrt(146), Matrix([sqrt(5), 1, 0]) / sqrt(6)]
    heights = [sqrt(Rational(5, 6)), sqrt(Rational(3, 5)), sqrt(Rational(15, 73)), 1]
    poles = [v for u in lines for v in (u, x.cross(u))]
    copies = [v + height*x for u, height in zip(lines, heights)
              for v in (u, x.cross(u), -u, -x.cross(u))]
    return [x] + poles + copies


def check_seed():
    rays = quarter_turn_seed()
    graph = orthogonality_graph(rays)
    bases = [set(b) for b in nx.enumerate_all_cliques(graph) if len(b) == 3]
    assert (len(graph), graph.number_of_edges(), len(bases), min(dict(graph.degree()).values())) == (25, 50, 10, 3)
    assert [b for b in bases if b.isdisjoint(graph[0])] == [{9+i, 13+i, 17+i} for i in range(4)]
    assert all(any(v in graph[j] for j in range(9, 13)) for v in range(21, 25))
    # Explicit colouring with x=0, opposite copies of groups 2 and 3.
    selected = {1, 3, 6, 7, 13, 15, 18, 20, 21}
    assert all(len(selected & b) == 1 for b in bases)
    assert not graph.subgraph(selected).number_of_edges()

    def factors(pairs):
        return {expand(rays[i].dot(rays[j])**2) for i, j in pairs} - {0}

    first = factors(combinations(range(1, 7), 2))
    extra = factors(product(range(1, 7), (7, 8)))
    assert first == {Rational(1, 2), Rational(9, 73), Rational(64, 73), Rational(25, 146), Rational(121, 146)}
    assert extra == {Rational(1, 6), Rational(5, 6), (3+sqrt(5))/6, (3-sqrt(5))/6,
                     expand((11+5*sqrt(5))**2/876), expand((11*sqrt(5)-5)**2/876)}
    for f in first | extra:
        norm = expand(f * f.subs(sqrt(5), -sqrt(5)))
        assert norm.is_Rational and norm.q % 5
        if f in extra:
            assert norm.q % 3 == 0


def check_grid_contacts():
    """Local cross products in one fixed grid, up to signed permutations."""
    grid = set(integer_rays(2))
    assert len(grid) == 49
    completions = {canon(cross(u, v)) for u, v in combinations(grid, 2) if dot(u, v) == 0} - grid
    orbits = Counter(tuple(sorted(map(abs, u))) for u in completions)
    assert orbits == {(1, 1, 4): 12, (1, 2, 5): 24, (2, 4, 5): 24}
    assert all(sum(dot(u, v) == 0 for v in grid) == 2 for u in completions)
    assert all(dot(u, v) != 0 for u, v in combinations(completions, 2))

    sizes = {(1, 0, 0): 0, (1, 1, 0): 6, (1, 2, 0): 14, (1, 1, 1): 12, (1, 1, 2): 18, (2, 2, 1): 19}
    assert {tuple(sorted(map(abs, x))) for x in grid} == {tuple(sorted(x)) for x in sizes}
    for x, size in sizes.items():
        normals = {canon(cross(x, y)) for y in grid - {x}} - grid
        assert len(normals) == size
        partners = {(u, v) for u, v in combinations(sorted(normals), 2) if dot(u, v) == 0}
        if x == (1, 1, 2):
            assert partners == {((1, 3, -2), (4, -2, -1)), ((2, -4, 1), (3, 1, -2))}
        else:
            assert not partners


def phase_example():
    """Cabello's set in the phase convention of Corollary 8.2, with common sum zero."""
    omega = (-1 + I * sqrt(3)) / 2
    rays = [Matrix.eye(3)[:, i] for i in range(3)]
    for i, j in combinations(range(3), 2):
        for sign, k in product((-1, 1), range(3)):
            rays.append(rays[i] + sign * omega**k * rays[j])
    for first, second, k in product((-1, 1), (-1, 1), range(3)):
        rays.append(Matrix([1, first * omega**k, second * omega**((-k) % 3)]))
    return rays


def pair(i, j):
    return (min(i, j), max(i, j))


def path_certificate(graph):
    """Return exact path multiplicities and residual diagonals, or None if undecided.

    The LP proposes a positive combination. Only the integer replay proves an obstruction.
    The caller handles four-cycles separately.
    """
    paths = defaultdict(list)
    for b, c in graph.edges:
        for a, d in product(graph[b], graph[c]):
            if a != c and d != b and a != d:
                path = (a, b, c, d) if a < d else (d, c, b, a)
                paths[pair(a, d)].append(path)
    columns = {pair(i, j): index for index, (i, j) in enumerate(nx.non_edges(graph))}
    assert all(ends in columns for ends in paths), "four-cycle"
    differences = [row for group in paths.values() for row in permutations(group, 2)]
    if not differences:
        return None

    matrix = np.zeros((len(columns), len(differences)), dtype=int)
    for j, (left, right) in enumerate(differences):
        for sign, (a, b, c, d) in [(1, left), (-1, right)]:
            for diagonal in (pair(a, c), pair(b, d)):
                if diagonal in columns:
                    matrix[columns[diagonal], j] += sign
    positive = sum(matrix[columns[ends]] for ends in paths)
    result = linprog(np.ones(len(differences)), A_ub=-np.vstack((matrix, positive)),
                     b_ub=[0] * len(columns) + [-1])
    if not result.success:
        return None

    weights = [Fraction(float(x)).limit_denominator(10000) for x in result.x]
    denominator = lcm(*(x.denominator for x in weights))
    certificate = {row: int(weight * denominator) for row, weight in zip(differences, weights) if weight}
    residual = Counter()
    for (left, right), multiple in certificate.items():
        assert multiple > 0 and left[0] == right[0] and left[-1] == right[-1]
        for count, (a, b, c, d) in [(multiple, left), (-multiple, right)]:
            assert len({a, b, c, d}) == 4 and nx.is_path(graph, (a, b, c, d))
            residual[pair(a, c)] += count
            residual[pair(b, d)] += count
    residual = {p: count for p, count in residual.items() if count and not graph.has_edge(*p)}
    assert all(count > 0 for count in residual.values())
    assert any(p in paths for p in residual)
    return certificate, residual


def check_basis_obstruction(graph):
    assert nx.is_path(graph, (8, 9, 10, 8))
    for j, u, v in [(8, 2, 3), (9, 6, 4), (10, 7, 5)]:
        assert nx.is_path(graph, (0, u, v, 1)) and nx.is_path(graph, (u, j, v))


def normal(u, v):
    """Common Hermitian perpendicular."""
    return u.cross(v).conjugate().applyfunc(expand)


def complex_examples():
    z = Matrix([0, 0, 1])
    h = Matrix([1, 0, 0])
    cosine = Rational(3, 5)
    k = Matrix([cosine, Rational(4, 5), 0])
    pole_p = normal(z, h)
    pole_q = normal(z, k)

    def four_rays(a, b):
        # A,C and B,D are perpendicular pairs in the two planes.
        return (h + a*z, h + b*z, conjugate(a)*k - cosine*z, conjugate(b)*k - cosine*z)

    A, B, C, D = four_rays(1 + I, 2 + I)
    U, V = normal(A, D), normal(B, C)
    yield 3, [normal(V, z), normal(U, z), pole_p, pole_q, A, C, B, D, U, V, z]
    last = normal(U, V)
    first = normal(last, z + normal(last, z))
    yield 10, [first, normal(first, z), A, B, C, D, pole_p, U, V, pole_q, z, last]

    A, B, C, D = four_rays(1, (-297 + 24*I*sqrt(91)) / 625)
    m6, m9 = normal(A, pole_p), normal(B, pole_p)
    m7, m8 = normal(C, pole_q), normal(D, pole_q)
    yield 8, [normal(m6, m8), normal(m7, m9), A, D, C, B, m6, m7, m8, m9, pole_p, pole_q]

    u, v, w = [Matrix([1, phase, 0]) for phase in (1, I, (3 + 4*I)/5)]
    yield 15, [normal(z, u), z, u + 2*z, u - z, v - z, v + 2*z, w + 2*z, w - z,
               normal(z, v), normal(z, w), h + z, -2*h + z]


def orthogonality_graph(rays):
    graph = nx.empty_graph(len(rays))
    for i, j in combinations(graph, 2):
        u, v = rays[i], rays[j]
        assert normal(u, v).is_zero_matrix is False, (i, j, "coincident or zero")
        overlap = expand(u.conjugate().dot(v))
        assert overlap.is_zero is not None, (i, j, overlap)
        if overlap.is_zero:
            graph.add_edge(i, j)
    return graph


if __name__ == "__main__":
    check_plane_bounds()
    check_conway_kochen()
    check_grid_contacts()
    print("All 31 deletion closures, colouring witnesses and the height-two contact table verified.")
    for axis in [(4, 5, 6), (1, 1, 1)]:
        check_quarter_turns(axis)
    print("Both quarter-turn examples avoid every exceptional equation in Theorem 13.1.")
    check_seed()
    print("25-ray seed, colouring and horizontal product factors verified.")
    phase = orthogonality_graph(phase_example())
    assert (len(phase), phase.number_of_edges(), sum(nx.triangles(phase).values()) // 3) == (33, 78, 14)
    check_mixed_forest(phase)
    clauses = [[-u-1, -v-1] for u, v in phase.edges]
    clauses.extend([v+1 for v in t] for t in nx.enumerate_all_cliques(phase) if len(t) == 3)
    with Glucose4(bootstrap_with=clauses) as solver:
        assert not solver.solve()
    print("Plane budgets, the eight mixed bases at 31 rays and the (33, 78, 14) phase example verified.")

    data = json.loads((HERE / "mugs.json").read_text())
    graphs = [nx.from_graph6_bytes(s.encode()) for order in ("10", "11", "12") for s in data[order]]
    excluded = set()
    for number, graph in enumerate(graphs, 1):
        proof = path_certificate(graph)
        if proof:
            certificate, residual = proof
            print(f"Graph {number:2}: {sum(certificate.values())} path differences leave {residual}")
            excluded.add(number)
    check_basis_obstruction(graphs[6])
    excluded.add(7)
    admitted = set()
    for number, rays in complex_examples():
        assert nx.utils.graphs_equal(orthogonality_graph(rays), graphs[number - 1])
        admitted.add(number)
    assert excluded == set(range(1, 18)) - admitted
    print("13 complex obstructions and four exact faithful complex embeddings verified.")
