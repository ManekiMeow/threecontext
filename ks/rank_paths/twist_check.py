"""Finite sign certificate for the dimension-six path table in twist.md."""

from itertools import combinations


SECTORS = range(12)
WORDS = "0120 2112 0211 1202 2000 1021"
BLOCKS = [tuple(3*i + int(x) for i, x in enumerate(w)) for w in WORDS.split()]
NEGATIVE = {
    (0, 1, 9), (0, 2, 3), (0, 3, 4), (0, 3, 6), (0, 3, 9), (0, 6, 8),
    (1, 2, 8), (1, 3, 4), (1, 4, 9), (1, 8, 9), (1, 9, 10),
    (2, 3, 8), (2, 6, 8), (2, 8, 10), (2, 9, 10),
    (3, 4, 8), (3, 4, 10), (3, 8, 9), (3, 9, 10), (4, 6, 8),
    (6, 8, 9), (6, 9, 10),
}


def check():
    incident = [{i for i, b in enumerate(BLOCKS) if a in b} for a in SECTORS]
    assert len(BLOCKS) == 6 and all(len(s) == 2 for s in incident)
    assert all(len(x & y) <= 1 for x, y in combinations(incident, 2))
    closed = [{b for b in SECTORS if incident[a] & incident[b]} for a in SECTORS]
    assert all(a & b for a, b in combinations(closed, 2))
    assert not any(t in NEGATIVE for b in BLOCKS for t in combinations(b, 3))

    def witnesses(t):
        return set.intersection(*(closed[a] for a in t))

    def odd(t):
        return sum(f in NEGATIVE for f in combinations(t, 3)) % 2

    triangles = {t for t in combinations(SECTORS, 3) if witnesses(t)}
    assert NEGATIVE <= triangles
    count = 0
    for t in combinations(SECTORS, 4):
        # A graph on four vertices has a spanning cycle iff every degree
        # is at least two. The closed neighbourhood also counts the centre.
        cycle = all(len(closed[a].intersection(t)) >= 3 for a in t)
        if witnesses(t) or cycle:
            assert not odd(t)
            count += 1
    obstruction = (0, 1, 3, 6)
    assert set(combinations(obstruction, 3)) <= triangles
    assert odd(obstruction)
    print(f"{len(triangles)} triangles, {count} tetrahedra, "
          f"{len(NEGATIVE)} negative signs, obstruction {obstruction}")


if __name__ == "__main__":
    check()
