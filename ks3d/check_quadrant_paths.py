"""Exact quadrant sweeps on the fixed integer 31-ray example (sections 21–22).

Run with python3 ks3d/check_quadrant_paths.py. No graph generation, angular
sampling, or enumeration of basis choices is needed.
"""

import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, pairwise
from math import prod
from pathlib import Path

import networkx as nx

from rays import canon, cross, dot, structure


def step_sectors(rays, centre):
    """Signs in each cell modulo a half turn, immediately after a boundary."""
    x = rays[centre]
    lines = set()
    for v in rays:
        normal = cross(x, v)
        if any(normal):
            lines.update((canon(normal), canon(cross(x, normal))))
    for first in sorted(lines):
        second = cross(x, first)
        signs = {}
        for i, v in enumerate(rays):
            if i == centre:
                continue
            a, b = dot(first, v), dot(second, v)
            # At angle +0 a zero dot product takes the sign of its derivative.
            a, b = a or b, b or -a
            assert a and b
            if a*b < 0:
                signs[i] = 0
            else:
                signs[i] = 1 if a*(dot(x, v) or 1) > 0 else -1
        yield signs


def forced_path(graph, bases, centre, signs):
    """Recover a directed path in the restricted colouring, then a pole-only path."""
    poles = set(graph[centre])
    survivors = [b for b in bases if poles.isdisjoint(b)]
    pairs = []
    for b in bases:
        contact = poles.intersection(b)
        if len(contact) == 1 and not signs[next(iter(contact))]:
            pairs.append([v for v in b if v not in poles])
    eligible = [[v for v in b if signs[v]] for b in survivors]
    assert all(1 <= len(row) <= 2 for row in eligible)
    nodes = set().union(*pairs, *eligible)
    arcs = nx.DiGraph()
    arcs.add_nodes_from(nodes)
    for a, b in graph.subgraph(nodes).edges:
        assert signs[a] == -signs[b] != 0
        arcs.add_edge(*((a, b) if signs[a] > 0 else (b, a)))
    for a, b in pairs:
        assert signs[a] == -signs[b] != 0
        arcs.add_edge(*((a, b) if signs[a] < 0 else (b, a)))

    def shortest(choices):
        sources = {i for i in choices if signs[i] > 0}
        sinks = {i for i in choices if signs[i] < 0}
        paths = nx.multi_source_dijkstra_path(arcs, sources)
        options = [paths[v] for v in sinks if v in paths]
        assert options
        path = min(options, key=len)
        assert all(signs[v] == (-1)**j for j, v in enumerate(path))
        return path

    # One deterministic choice per survivor. The endpoint labels give the
    # two height formulas, even if an occurrence also belongs to another basis.
    choices = {max(row, key=signs.get): b for row, b in zip(eligible, survivors)}
    witness = shortest(choices)
    pair_sets = {frozenset(pair) for pair in pairs}
    assert all(frozenset((u, v)) in pair_sets for u, v in zip(witness[1::2], witness[2::2]))

    for row in eligible:
        if len(row) == 2:
            a, b = row
            assert signs[a] == -signs[b] != 0
            arcs.add_edge(*((a, b) if signs[a] < 0 else (b, a)))
    forced = shortest([row[0] for row in eligible if len(row) == 1])
    return forced, witness, choices


def verify_product(rays, centre, path, choices):
    """Replay the actual signed steps, then the equation with all heights eliminated."""
    x = rays[centre]
    scale = dot(x, x)
    heights = [dot(x, v) for v in rays]

    def horizontal(i, j):
        return scale*dot(rays[i], rays[j]) - heights[i]*heights[j]

    def squared_cosine(i, j):
        return Fraction(horizontal(i, j)**2, horizontal(i, i)*horizontal(j, j))

    def height_fourth(i):
        a, b = [v for v in choices[i] if v != i]
        value = squared_cosine(i, a)*squared_cosine(i, b)/squared_cosine(a, b)
        assert value == Fraction(heights[i]**2, horizontal(i, i))**2
        return value

    v, w = path[0], path[-1]
    assert choices[v] != choices[w]
    positions = path[::2] + [w]
    for i, j in pairwise(positions[:-1]):
        assert horizontal(i, j)*heights[i]*heights[j] > 0
    assert horizontal(positions[-2], w)*heights[positions[-2]]*heights[w] < 0
    factors = [squared_cosine(a, b) for a, b in pairwise(positions)]
    assert all(0 < value <= 1 for value in factors)
    assert len(factors) == 1 or max(factors) < 1
    assert height_fourth(v)*height_fourth(w) == prod(factors)**2


def check_six_paths(rays, graph, bases):
    """Replay Proposition 24.1 on one generic orthogonal frame."""
    frame = [(9, 5, 29), (6152, -2159, -1537), (58, 203, -53)]
    assert all(not dot(a, b) for a, b in combinations(frame, 2))
    colours = {}
    for v, ray in enumerate(rays):
        x, y, z = (dot(axis, ray) for axis in frame)
        assert x*y*z
        colours[v] = 2*int(x*y > 0) + int(x*z > 0)
    assert all(colours[a] != colours[b] for a, b in graph.edges)
    lengths = []
    for first, second in combinations(range(4), 2):
        eligible = {v for v in graph if colours[v] in (first, second)}
        arcs = nx.DiGraph()
        arcs.add_nodes_from(eligible)
        for u, v in graph.subgraph(eligible).edges:
            arcs.add_edge(*((u, v) if colours[u] == first else (v, u)))
        forced = set()
        for basis in bases:
            choices = eligible.intersection(basis)
            if len(choices) == 1:
                forced.update(choices)
            else:
                u, v = choices
                arcs.add_edges_from(((u, v), (v, u)))
        sources = {v for v in forced if colours[v] == first}
        distances = nx.multi_source_dijkstra_path_length(arcs, sources)
        length = min(distances[v] for v in forced - sources if v in distances)
        assert length % 2
        lengths.append(length)
    assert sum(lengths) <= graph.number_of_edges()
    return lengths


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("found_sets.json").read_text())
    rays = [tuple(v) for v in data["min_height2"]]
    edges, bases = structure(rays)
    graph = nx.Graph(edges)
    lengths, products = Counter(), Counter()
    for centre in range(len(rays)):
        for signs in step_sectors(rays, centre):
            path, witness, choices = forced_path(graph, bases, centre, signs)
            verify_product(rays, centre, witness, choices)
            lengths[len(path)-1] += 1
            products[len(witness)//2] += 1
    print("Centres:", len(rays), "  orientation cells:", sum(lengths.values()))
    print("Shortest forced path lengths:", dict(sorted(lengths.items())))
    print("Factors in exact products:", dict(sorted(products.items())))
    print("Six colour-pair path lengths:", check_six_paths(rays, graph, bases))
