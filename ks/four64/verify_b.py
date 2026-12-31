"""Verify the Route B construction directly in dimension 192, in integers."""
import argparse
import csv
from itertools import combinations, product
from pathlib import Path

from verify import COORDS, MASKS, dot, sign_row


def vectors():
    # Coordinates of the second label are in ordinary left-to-right order.
    def original(i, j, t):
        a, b = COORDS[t]
        if i == 2 and j == 1:
            b = (1-b[0], b[1], b[2])
        return sign_row(MASKS[i], a, b)

    def mix(i, weights, t):
        return [w*z for j, w in enumerate(weights) for z in original(i, j, t)]

    for i in range(3):
        j, k = [s for s in range(3) if s != i]
        for mode, t in product(range(3), range(64)):
            w = [0, 0, 0]
            if mode == 0:
                w[i] = 1
            else:
                w[j], w[k] = 1, (1 if mode == 1 else -1)
            yield mix(i, w, t)
    for s, t in product(range(3), range(64)):
        yield mix(3, [2-3*int(j == s) for j in range(3)], t)


def verify(directory=None):
    rows = list(vectors())
    assert len(rows) == 768 and all(len(r) == 192 for r in rows)
    gram = [[0]*768 for _ in rows]
    norms = [dot(v, v) for v in rows]
    assert min(norms) > 0
    for i in range(768):
        gram[i][i] = norms[i]
        for j in range(i):
            gram[i][j] = gram[j][i] = dot(rows[i], rows[j])
            assert gram[i][j]**2 < norms[i]*norms[j]
    A, B, C, D = [range(i*192, (i+1)*192) for i in range(4)]
    marked = set(A[:64]) | set(B[:64]) | set(C[:64])
    for cover in (A, B, C, D, marked):
        assert len(cover) == 192
        assert all(gram[i][j] == 0 for i, j in combinations(cover, 2))

    # Mixed plus rows and first row of the final three-by-three transformation.
    witness = [64 + COORDS.index(((0, 0, 0), (1, 0, 0))), 256, 448, 576]
    assert [[gram[i][j] for j in witness] for i in witness] == [
        [128, 16, 16, 64], [16, 128, 16, 16],
        [16, 16, 128, 16], [64, 16, 16, 576]]
    contacts = [{j for j, x in enumerate(r) if x and j != i} for i, r in enumerate(gram)]
    count = 0
    for a in A:
        for b in contacts[a].intersection(B):
            common = contacts[a] & contacts[b]
            for c in common.intersection(C):
                last = common.intersection(D) & contacts[c]
                if last:
                    assert marked.isdisjoint([a, b, c]) and marked.isdisjoint(last)
                    count += len(last)
    assert count == 98304
    if directory is not None:
        directory.mkdir(parents=True, exist_ok=True)
        ids = [f"w{i:03d}" for i in range(768)]
        with (directory / "route_b_vectors.csv").open("w", newline="") as out:
            writer = csv.writer(out, lineterminator="\n")
            writer.writerow(["ray", "cover", "marked", "squared_norm"] +
                            [f"block{j}_{v:02d}" for j in range(3) for v in range(64)])
            for i, row in enumerate(rows):
                writer.writerow([ids[i], i//192+1, int(i in marked), norms[i], *row])
        with (directory / "route_b_gram.csv").open("w", newline="") as out:
            writer = csv.writer(out, lineterminator="\n")
            writer.writerow(["ray"] + ids)
            writer.writerows([name, *r] for name, r in zip(ids, gram))
    print("768 distinct rays. Four covers and one marked basis verified.")
    print(f"{count} contacting transversals, all missing the marked basis.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path, help="directory for exact Route B tables")
    verify(parser.parse_args().export)
