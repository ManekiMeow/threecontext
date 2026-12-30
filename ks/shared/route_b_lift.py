"""Finite six-sector incidence check for lifting a K4-free formal path table."""

from itertools import combinations, product

# Each digit is a sector in the corresponding one of four covers.
DECOMPOSITIONS = (
    "0013 2300 5155 4441 3224 1532",
    "0102 1020 4315 5243 2434 3551",
    "0230 5001 1354 4123 3412 2545",
)
MARKED = ({1, 2}, {1, 2}, {1}, {1})


def check():
    rows = range(4)
    sectors = range(6)
    vertices = set(product(rows, sectors))
    blocks = []
    edges = set()
    for line in DECOMPOSITIONS:
        partition = [tuple(map(int, word)) for word in line.split()]
        assert len(partition) == 6 and all(len(b) == 4 for b in partition)
        assert all(set(col) == set(sectors) for col in zip(*partition))
        for b in partition:
            assert sum(b[i] in MARKED[i] for i in rows) == 1
            assert b.count(0) <= 2
            for i, j in combinations(rows, 2):
                edge = ((i, b[i]), (j, b[j]))
                assert edge not in edges
                edges.add(edge)
        blocks.extend(partition)

    transversals = {
        b
        for b in product(sectors, repeat=4)
        if all(((i, b[i]), (j, b[j])) in edges for i, j in combinations(rows, 2))
    }
    assert transversals == set(blocks) | {(0, 0, 0, 0)}
    assert len(set(blocks)) == 18
    assert sum(map(len, MARKED)) == 6 and all(0 not in m for m in MARKED)

    seen = {(0, 0)}
    while True:
        grown = seen | {z for e in edges if seen.intersection(e) for z in e}
        if grown == seen:
            break
        seen = grown
    assert seen == vertices
    print(
        f"{len(vertices)} sectors, {len(edges)} unique pairs, "
        f"{len(blocks)} listed K4s and one extra. Connected. "
        "The marked 6-set hits every listed K4 and misses the extra one."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check()
