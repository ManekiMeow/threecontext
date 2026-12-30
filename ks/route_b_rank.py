"""Integer sum-of-squares certificates for the orthogonal ranks in §5.4.

The two text files need no solver. A row is labelled 'global', or by a
vertex of the 32-group graph. The remaining fields are integer coefficients.
The global row combines I followed by the P_i in sorted order. A row at v
combines P_v followed by the products P_u P_v for u in sorted N_H(v).
The squared Hilbert-Schmidt norms of these combinations are nonnegative.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path

from route_b_examples import graph8, graph16, INTEGRAL, INTEGRAL16


def verify(adj, colouring, copies, upper):
    # The upper bound assigns one orthogonal coordinate to each (class,
    # clone index). Each class is a clique in H, hence independent in G.
    classes = [line.split() for line in colouring.splitlines()]
    assert len(classes) * copies == upper
    assert sorted(x for c in classes for x in c) == sorted(adj)
    assert all(x == y or y in adj[x] for c in classes for x, y in product(c, repeat=2))

    # Each P_v is an orthogonal projector of rank m.  In an orthogonal
    # representation, m=copies and D is the ambient dimension. Expand
    # the sum of squares divided by m and collect the real traces.
    coeff = Counter()
    path = Path(__file__).with_name(f"route_b_rank{8 * copies}.txt")
    for line in path.read_text().splitlines():
        label, *fields = line.split()
        if label == "global":
            words = [()] + [(x,) for x in sorted(adj)]
        else:
            words = [(label,)] + [(x, label) for x in sorted(adj[label])]
        assert len(fields) == len(words)
        row = list(zip(words, map(int, fields)))
        for (u, a), (v, b) in product(row, repeat=2):
            # Real trace of u* v, where * reverses the word. Repeated
            # labels are adjacent cyclically, so idempotence removes them.
            # Up to three labels remain. Cyclic rotation and reversal
            # leave the real trace unchanged, so sorting is valid.
            key = tuple(sorted(set(u + v)))
            if len(key) >= 2 and key[1] not in adj[key[0]]:
                continue
            if len(key) == 3 and not all(key[2] in adj[x] for x in key[:2]):
                continue
            coeff[key] += a * b

    # Empty word contributes D/m, singleton words contribute 1.
    # Absolute values of the other normalized traces are at most 1,
    # since a product of projections has norm <= 1 and rank <= m.
    leading = coeff[()]
    constant = sum(coeff[x,] for x in adj)
    error = sum(abs(c) for key, c in coeff.items() if len(key) >= 2)
    assert leading > 0
    bound = Fraction(-constant - error, leading)
    print(f"m={copies}: leading={leading}, constant={constant}, error={error}")
    print(f"D/m >= {bound}, so {upper - 1} < D <= {upper} for minimal D.")
    assert upper - 1 < copies * bound <= upper


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    verify(graph8()[0], INTEGRAL, 1, 10)
    verify(graph16()[0], INTEGRAL16, 2, 18)
