"""Verify four real bases in dimension 64 using the complete integer Gram matrix."""
import argparse
import csv
from collections import Counter
from itertools import combinations, product
from pathlib import Path


def bits(s):
    return tuple(map(int, s))


MASKS = tuple(map(bits, ("000", "110", "101", "011")))
V = tuple(product(range(2), repeat=3))
COORDS = tuple(product(V, repeat=2))
LABELS = tuple(product(MASKS, V, V))
COVERS = tuple(range(64*i, 64*i+64) for i in range(4))


def pi(u):
    r, s, t = u
    return (r+s) % 2, (s+t) % 2, (r*s+s*t+t*r) % 2


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def sign_row(m, a, b):
    row = []
    for x, u in COORDS:
        mu = tuple(s*t for s, t in zip(m, u))
        exponent = dot(a, x) + dot(b, pi(u)) + dot(x, mu) + (m == MASKS[0])*u[0]
        row.append((-1)**exponent)
    return row


def verify():
    rows = [sign_row(*label) for label in LABELS]
    assert len(rows) == 256 and all(len(r) == 64 and set(r) <= {-1, 1} for r in rows)
    gram = [[dot(x, y) for y in rows] for x in rows]
    for cover in COVERS:
        for i, j in product(cover, repeat=2):
            assert gram[i][j] == 64*int(i == j)
    for A, B in combinations(COVERS, 2):
        counts = Counter(gram[i][j] for i, j in product(A, B))
        assert counts == {0: 3072, 16: 640, -16: 384}
    print("Four orthonormal bases, 256 distinct rays. Every cross inner product is 0 or ±1/4.")

    contacts = [{j for j, v in enumerate(row) if i != j and v}
                for i, row in enumerate(gram)]
    for i, neighbours in enumerate(contacts):
        assert all(len(neighbours.intersection(B)) == (0 if i in B else 16) for B in COVERS)
    # No reduction by symmetry. A K4 must extend an edge in the first two covers.
    A, B, C, D = COVERS
    edges = tests = 0
    for i, j in product(A, B):
        if not gram[i][j]:
            continue
        edges += 1
        common = contacts[i] & contacts[j]
        left, right = common.intersection(C), common.intersection(D)
        assert len(left) == len(right) == 4
        for k, l in product(left, right):
            tests += 1
            assert gram[k][l] == 0, (i, j, k, l)
    assert (edges, tests) == (1024, 16384)
    print(f"{edges} first-pair contacts, {tests} possible extensions, no contacting transversal.")
    return rows, gram, contacts


def string(t):
    return "".join(map(str, t))


def export(directory, rows, gram, contacts):
    directory.mkdir(exist_ok=True, parents=True)
    ids = [f"v{i:03d}" for i in range(256)]

    def write(name, header, data):
        with (directory / name).open("w", newline="", encoding="utf-8") as out:
            writer = csv.writer(out, lineterminator="\n")
            writer.writerow(header)
            writer.writerows(data)

    write("signs.csv", ["ray", "mask", "a", "b"] +
          [f"x{string(x)}_u{string(u)}" for x, u in COORDS],
          ([i, *map(string, label), *r] for i, label, r in zip(ids, LABELS, rows)))
    write("gram64.csv", ["ray"] + ids, ([i, *r] for i, r in zip(ids, gram)))
    write("contacts.csv", ["first", "second", "inner_product_times_64"],
          ((ids[i], ids[j], gram[i][j]) for i in range(256)
           for j in sorted(contacts[i]) if j > i))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path, help="directory for three exact CSV tables")
    args = parser.parse_args()
    tables = verify()
    if args.export:
        export(args.export, *tables)
