"""Refine the global two-root model by considering paths in both orders."""

import countmat
import fastcancel
import neighbour_sums
import pathcov
import slope_cuts
import swapped
import swapped_twice
import wedges


def apply(s, dimension19):
    """Call after coupled.apply and the two second-projection tables."""
    neighbour_sums.apply(s)
    swapped.apply(s, mode="medium")
    swapped_twice.apply(s)
    countmat.apply(s)
    pathcov.apply(s, same=False)
    wedges.apply(s)
    fastcancel.apply(s)
    D, C, Q = [32 * s.var("four", "sum", c) for c in "DCQ"]
    X = 32 * s.var("four", "fifth")
    slope_cuts.apply(s, D, Q, dimension19, C, X)
    # Theorem 3.48u, with the two choices for the maximum.
    fifth = 5760 * X - 1440 * (D + 2 * C) - 992 * Q + 34803 * s.one
    s.pos.extend([fifth, 7 * fifth + 4032 * Q - 80244 * s.one])
    # Notes 105–108 and 110. Use the two linear inequalities of Theorem 3.48r.
    s.pos.extend(
        [
            12 * Q - 217 * s.one,
            11769 * s.one - 340 * Q - 256 * (D + 2 * C),
            1173 * s.one + 20 * Q - 80 * (D + 2 * C),
            68749 * s.one - 50000 * D,
            243 * s.one - 8 * (Q + D + C),
            1535 * s.one - 40 * (D + C) - 56 * Q,
        ]
    )
