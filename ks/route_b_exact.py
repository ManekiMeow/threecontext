"""Sharp dimension bounds for every clone multiplicity of the two §5.4 graphs.

This certificate uses only integer matrix arithmetic and the definitions
of the base graphs. No SDP package is needed. Keep assertions enabled.
"""

from collections import Counter
from itertools import combinations
import json
from pathlib import Path

from route_b_examples import graph8, graph16, INTEGRAL, INTEGRAL16


def positive(matrix):
    """Fraction-free elimination checks the leading principal minors."""
    n = len(matrix)
    assert n > 0 and all(len(row) == n for row in matrix)
    assert all(type(x) is int for row in matrix for x in row)
    assert all(matrix[i][j] == matrix[j][i] for i, j in combinations(range(n), 2))
    A = [row.copy() for row in matrix]
    prev = 1
    for i in range(n):
        diag = A[i][i]
        assert diag > 0
        for j in range(i + 1, n):
            for k in range(j, n):
                A[j][k], rem = divmod(diag * A[j][k] - A[i][j] * A[i][k], prev)
                assert rem == 0
        prev = diag


def check_gram(adj, blocks):
    # A row of V names a combination of I and the listed projectors.
    # The block contributes the trace of R times the resulting quadratic
    # form with coefficient matrix Z. R is I, P_x, or I-sum_{x in C}P_x.
    total = Counter()
    for name, V, Z in blocks:
        if name == "global":
            labels = sorted(adj)
            terms = [((), 1)]
        elif name in adj:
            labels = sorted(adj[name])
            terms = [((name,), 1)]
        else:
            C = name.split()
            assert len(C) == len(set(C)) == 8 and set(C) <= adj.keys()
            assert all(y not in adj[x] for x, y in combinations(C, 2))
            labels = sorted(set(adj) - set(C))
            terms = [((), 1)] + [((x,), -1) for x in C]
        positive(Z)
        assert len(Z) == len(V)
        assert all(len(row) == len(labels) + 1 and all(type(x) is int for x in row) for row in V)
        # Form V^T Z V, checking the affine cancellation independently.
        columns = list(zip(*V))
        words = [()] + [(x,) for x in labels]
        for j, col in enumerate(columns):
            zcol = [sum(a * b for a, b in zip(row, col)) for row in Z]
            for i, left in enumerate(columns):
                value = sum(a * b for a, b in zip(left, zcol))
                if not value:
                    continue
                for root, sign in terms:
                    # At most three projections appear. Their real trace
                    # is invariant under all permutations and repeats collapse.
                    word = tuple(sorted(set(words[i] + root + words[j])))
                    if all(y in adj[x] for x, y in combinations(word, 2)):
                        total[word] += sign * value
    assert all(value == 0 for word, value in total.items() if len(word) >= 2)
    return total[()], sum(total[v,] for v in adj)


def check_colours(adj, classes, r, count):
    assert len(classes) == count
    assert Counter(v for group in classes for v in group) == {v: r for v in adj}
    for group in classes:
        assert all(y in adj[x] for x, y in combinations(group, 2))


def verify(d):
    adj = (graph8 if d == 8 else graph16)()[0]
    data = json.loads(Path(__file__).with_name(f"route_b_exact{d}.json").read_text())
    scale = data["scale"]
    assert type(scale) is int and scale > 0
    a, b = check_gram(adj, data["blocks"])
    assert (a, b) == (3 * scale, -(28 if d == 8 else 27) * scale)
    one = INTEGRAL if d == 8 else INTEGRAL16
    check_colours(adj, [line.split() for line in one.splitlines()], 1, 10 if d == 8 else 9)
    if d == 8:
        for r in (2, 3):
            check_colours(adj, data[f"colours{r}"], r, (28 * r + 2) // 3)
    print(
        f"graph{d}: {len(data['blocks'])} PSD blocks, {a} D/r {b:+d} >= 0. All colourings verified."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for d in (8, 16):
        verify(d)
