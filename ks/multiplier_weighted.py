"""Weighted all-H fourth-moment certificate for p=1153, e=6.

This uses the signed four-cycle orbit indexing and fraction-free
positive-definiteness routine in multiplier_aggregate.py.
"""

import json
from pathlib import Path
import sys

from multiplier_aggregate import check_graph, positive_definite, signed_orbits, subgroup


def cyclic_order(p, e):
    root = next(r for r in range(2, p) if len({pow(r, j, p) for j in range(p - 1)}) == p - 1)
    return [pow(root, e * j, p) for j in range((p - 1) // e)]


def verify(p, e, penalty, sequence, coeff):
    H = subgroup(p, e)
    h = len(H)
    order = cyclic_order(p, e)
    assert len(sequence) == h and all(type(x) is int for x in sequence)
    assert type(penalty) is int and all(type(x) is int for x in coeff)
    # Autocorrelations lambda(t) = sum_x u(x)u(tx), with x,t in H.
    corr = {
        t: sum(x * sequence[(i + k) % h] for i, x in enumerate(sequence))
        for k, t in enumerate(order)
    }
    assert 3 * corr[1] < 4 * penalty
    labels, count = signed_orbits(p, e)
    assert count == len(coeff)
    coeff = [0] + coeff
    for r, block in labels.items():
        middle = sorted(x for x in H if (x - r) % p in H)
        diag = [corr[1] - corr[(1 - r * pow(x, -1, p)) % p] for x in middle]
        matrix = [
            [
                (diag[i] if i == j else 0)
                - penalty * int(r == 1)
                + (coeff[v] if v >= 0 else -coeff[-v])
                for j, v in enumerate(row)
            ]
            for i, row in enumerate(block)
        ]
        n = len(matrix)
        if r != 1 and n:
            matrix = [
                [
                    matrix[i][j] - matrix[i][-1] - matrix[-1][j] + matrix[-1][-1]
                    for j in range(n - 1)
                ]
                for i in range(n - 1)
            ]
        positive_definite(matrix)
    print(
        f"p={p}, e={e}: {count} coefficients, {len(labels)} PSD checks, "
        f"upper bound {3 * corr[1] - 4 * penalty}"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    args = json.loads(Path(__file__).with_name("multiplier_weighted.json").read_text())
    for name in sys.argv[1:]:
        assert check_graph(Path(name)) == tuple(args[:2])
    verify(*args)
