"""Small block alignments for an intersecting pair of tens."""

import gzip
import json
import sys
from collections import Counter
from itertools import combinations, product
from pathlib import Path

from four_cycle import verify

FILE = Path(__file__).with_suffix(".json.gz")


def anchors(masks, t):
    """The first t rows and columns are low. Masks give all their neighbors."""
    assert len(masks) + t == 10
    H = [set() for _ in range(10)]
    for i in range(t):
        for j, mask in enumerate(masks, t):
            if mask >> i & 1:
                H[i].add(j)
                H[j].add(i)
    return H


def four():
    # Order the six pairs so complementary pairs sum to 13 in global indices.
    H = anchors((3, 5, 6, 9, 10, 12), 4)
    for i in range(4, 10):
        H[i].update((i, 13 - i))
    return H


def concurrent():
    # One common point and three pairs of singletons.
    H = anchors((7, 1, 1, 2, 2, 4, 4), 3)
    H[3].add(3)
    for i, j, a in product(range(3), range(3), range(2)):
        H[4 + 2 * i + a].add(4 + 2 * j + (a ^ (i == j)))
    return H


def triangular():
    # Pairs missing i, singletons i and the empty set.
    H = anchors((6, 5, 3, 1, 2, 4, 0), 3)
    H[9].update(range(6, 10))
    for i in range(3):
        H[3 + i].update((3 + i, 6 + i))
        H[6 + i].update((3 + i, 6 + i, 9))
    return H


def centers_adjacent(identity):
    # The center has index 2, two groups of wings have indices 3..6.
    # Among the three outsiders 7 is special and 8,9 are matched.
    H = anchors((3, 1, 1, 2, 2, 0, 0, 0), 2)
    H[2].update((2, 7))
    H[7].update((2, 7, 8, 9))
    for a in range(2):
        H[8 + a].update((7, 8 + a, 3 + a, 5 + a))
        for i in range(2):
            h = H[3 + 2 * i + a]
            h.add(8 + a)
            for j in range(2):
                h.add(3 + 2 * j + (a ^ ((i, j) not in identity)))
    return H


def centers_apart():
    # Each center meets the first wing in each group. Outsider 7 sees
    # both first wings. Each of 8,9 sees one second wing.
    H = anchors((3, 1, 1, 2, 2, 0, 0, 0), 2)
    H[2].update((3, 5))
    H[7].update((3, 5, 8, 9))
    for i in range(2):
        H[3 + 2 * i].update((2, 7, 9 - i))
        H[4 + 2 * i].update((4, 6, 8 + i))
        H[8 + i].update((4 + 2 * i, 5 - 2 * i, 7, 8 + i))
    return H


def fits(H):
    for side in (H, [{i for i in range(10) if j in H[i]} for j in range(10)]):
        if any(len(x) not in (3, 4) for x in side):
            return False
        for x, y in combinations(side, 2):
            m = len(x & y)
            if m not in (1, 2) or (m == 2 and 3 in (len(x), len(y))):
                return False
    return True


def one(E, fixed):
    """Fill the nine residual blocks of order two for a single low per side."""
    I = range(3)
    H = anchors((1, 1, 1, 0, 0, 0, 0, 0, 0), 1)
    for i in I:
        H[1 + i].update((1 + i, 4 + 2 * i, 5 + 2 * i))
        for a in range(2):
            H[4 + 2 * i + a].add(1 + i)
    free = []
    for i, j in product(I, repeat=2):
        if i == j:
            q = sum(a == i for a, _ in E)
            for a in range(q, 2):
                H[4 + 2 * i + a].add(4 + 2 * i + a)
        elif (i, j) in E:
            x = sorted(b for a, b in E if a == i).index(j)
            y = sorted(a for a, b in E if b == j).index(i)
            for a, b in product(range(2), repeat=2):
                if a == x or b == y:
                    H[4 + 2 * i + a].add(4 + 2 * j + b)
        else:
            free.append((i, j))
    for choices in product(range(2), repeat=len(free) - fixed):
        G = [set(s) for s in H]
        for (i, j), flip in zip(free, (0,) * fixed + choices, strict=True):
            for a in range(2):
                G[4 + 2 * i + a].add(4 + 2 * j + (flip ^ a))
        if fits(G):
            yield G


def cases():
    P = {(0, 1), (1, 0)}
    T = {(0, 1), (1, 2), (2, 0)}
    S = P | {(0, 2), (2, 0)}
    K = S | {(1, 2), (2, 1)}
    for j, (E, fixed) in enumerate(((set(), 2), (P, 1), (T, 0), (S, 0), (K, 0))):
        for H in one(E, fixed):
            yield (1, j), H
    yield (2, 0), centers_adjacent({(0, 0)})
    yield (2, 1), centers_adjacent({(0, 0), (1, 1)})
    yield (2, 2), centers_apart()
    yield (3, 0), concurrent()
    yield (3, 1), triangular()
    yield (4, 0), four()


def run(create=False):
    if not __debug__:
        raise ValueError("use ordinary assertions")
    if create:
        sys.path.insert(0, str(FILE.parent.parent))
        from reflected_31 import propose

        data = []
    else:
        data = json.loads(gzip.decompress(FILE.read_bytes()))
    counts = Counter()
    for i, (name, H) in enumerate(cases()):
        assert fits(H)
        if create:
            data.append(propose(H))
        verify(H, data[i])
        counts[name] += 1
    assert len(data) == sum(counts.values()) == 16
    print(dict(counts))
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    run("--generate" in sys.argv)
