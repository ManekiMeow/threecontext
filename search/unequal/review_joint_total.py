"""Apply the frame and trace bounds to both lists, projected roots and their transfers.

Requires joint_incidence. No additional coordinates. See JOINT_REVIEW_TOTAL.md.
"""

from joint_spectral import bounds, reversed_root, root
from unequal import total


def blocks(s, o, d):
    """Eliminate the optimizing component, then bound the root projection of S."""
    T, A, _ = s.incidence_parts[o, d]
    high = bounds(s.context_sizes)[0]
    swapped = reversed_root(o, d)
    moments = {
        (0, 0): root(s, o, d, "second"),
        (0, 1): root(s, o, d, "y"),
        (0, 2): root(s, *swapped, "y"),
        (1, 1): root(s, o, d, "mass2"),
        (1, 2): root(s, o, d, "mass_mix"),
        (2, 2): root(s, *swapped, "mass2"),
    }
    # Indices 1..8 of the incidence list. The zero index is unused.
    source = (None, 1, 2, 1, 2, 2, 1, 2, 1)
    mass = (0, 1, 2, 0, 0, 1, 2, 0, 0)

    def P(i, j):
        return moments[tuple(sorted((mass[i], mass[j])))]

    def entry(i, j):
        state = P(i, j)
        c = high * int(source[i] == source[j]) - 20
        return (high - 20) * c * (T[i][j] - state) - 400 * (A[i][j] - state)

    frame = [[entry(i, j) for j in range(1, 9)] for i in range(1, 9)]
    coeff = [{0: -1, 3: 2, 4: 2}] + [{i: 1, i + 4: 2} for i in range(1, 5)]

    def trace(i, j):
        projected = total(
            (x * y) * (A[k][l] - P(k, l)) for k, x in coeff[i].items() for l, y in coeff[j].items()
        )
        return (o[0] - 9) * (T[i][j] - P(i, j)) - projected

    return frame, [[trace(i, j) for j in range(5)] for i in range(5)]


def apply(s):
    n = len(s.ids)
    out = {}
    for o, d in sorted(s.incidence_parts):
        if (o, d) <= reversed_root(o, d):
            for M in blocks(s, o, d):
                s.blocks.append(M)
                out[o, d, len(M)] = M
    if len(s.ids) != n:
        raise ValueError("Missing prior incidence or spectral moments")
    return out
