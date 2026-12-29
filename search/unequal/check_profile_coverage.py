"""Reconcile the XYZ local catalogue with the referee's graph samples."""

import ast
from collections import Counter
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
TYPES = HERE.parent / "check31" / "programs" / "rows" / "types"
sys.path.insert(0, str(TYPES))

import graph_types
import pairtypes
from check_high_profiles import profiles


def violates(profile):
    (a, b, c), dest, edge, ((_, v, _), (u, _, _), (i, j, h)) = profile
    if not dest:
        return False
    r = c - i - j - h
    # In each order the number of unmarked neighbors excludes the opposite mark.
    return any(degree == 5 and (r < 1 or r + s < 8)
               for degree, s in ((u + edge, a - v), (v + edge, b - u)))


def check_graph(masks):
    """Check all six directions, including the actual five families of this graph."""
    assert len(masks) == 31 and all(0 <= m < 2**31 for m in masks)
    neighbors = [{i for i in range(31) if m >> i & 1} for m in masks]
    families = set()
    for i, adj in enumerate(neighbors):
        assert all(i in neighbors[j] for j in adj)
        for t, target in enumerate(graph_types.CTX):
            if len(adj.intersection(target)) == 5:
                families.add("X" if graph_types.context(i) == 2 else "Y" if t == 2 else "Z")
    case = "".join(sorted(families)) or "34"
    graph_types.valid(case, neighbors)
    return case, graph_types.pair_types(neighbors)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    expected = pairtypes.types("XYZ")
    assert expected == profiles(upper=5)
    banned = {p for p in expected if violates(p)}
    reported = json.loads((TYPES.parent / "missing_profiles.json").read_text())
    assert banned == {ast.literal_eval(p) for p in reported}
    seen = set()
    samples = Counter()
    graphs = json.loads((TYPES.parent / "base" / "cov.json").read_text())
    for masks in graphs:
        case, found = check_graph(masks)
        samples[case] += 1
        seen.update(found)
    assert seen == expected - banned
    print(f"{len(expected)} profiles, {len(banned)} impossible, "
          f"{len(seen)} witnessed by {len(graphs)} checked graphs.")
    print("Graphs by families present", dict(sorted(samples.items())))


if __name__ == "__main__":
    main()
