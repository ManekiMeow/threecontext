"""Exact two-term row-orthogonality screen for odd cyclic support masks.

The input describes the zero pattern, with no translation assumption on entries.
Report an odd cycle of antipodal offset classes and the row separation that
witnesses each edge. No cycle is inconclusive.
"""
import argparse
from collections import defaultdict, deque
import json
from pathlib import Path


def phase_cycle(order, offsets):
    support = set(offsets)
    if order % 2 == 0 or support != {(-a) % order for a in support}:
        raise ValueError("the screen requires odd order and a symmetric offset set")
    graph = defaultdict(dict)
    for t in range(1, order):
        overlap = support & {(a + t) % order for a in support}
        if len(overlap) == 2:
            a, b = sorted(overlap)
            assert (a + b) % order == t
            u, v = min(a, -a % order), min(b, -b % order)
            graph[u][v] = graph[v][u] = min(t, order - t)
    parent, color = {}, {}
    for root in sorted(graph):
        if root in parent:
            continue
        parent[root], color[root] = None, 0
        queue = deque([root])
        while queue:
            u = queue.popleft()
            for v in sorted(graph[u]):
                if v not in parent:
                    parent[v], color[v] = u, 1-color[u]
                    queue.append(v)
                elif color[v] == color[u]:
                    left, right = [u], [v]
                    while parent[left[-1]] is not None:
                        left.append(parent[left[-1]])
                    while right[-1] not in left:
                        right.append(parent[right[-1]])
                    cycle = left[:left.index(right[-1]) + 1] + list(reversed(right[:-1]))
                    shifts = [graph[a][b] for a, b in zip(cycle, cycle[1:] + cycle[:1])]
                    return cycle, shifts
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('patterns', type=Path, nargs='+')
    for path in parser.parse_args().patterns:
        data = json.loads(path.read_text())
        p = data['p']
        symmetric = {key: offsets for key, offsets in data['sets'].items()
                     if set(offsets) == {(-a) % p for a in offsets}}
        if not symmetric:
            print(path.name, 'no symmetric pairs to screen')
            continue
        result = {key: cycle for key, offsets in symmetric.items()
                  if (cycle := phase_cycle(p, offsets)) is not None}
        print(path.name, json.dumps(result) if result else 'no obstruction from this screen')


if __name__ == '__main__':
    main()
