"""Note 134. Fifth and fourth powers coupled to every pair, in every dimension."""

from model import Form


def apply(s, *, dim=False):
    """Add 18000 times (1), averaged over the three choices of pair."""
    D, C, Q = [32 * s.var("four", "sum", c) for c in "DCQ"]
    X = 32 * s.var("four", "fifth")
    h6 = 60 * s.var("four", "principal", "mu", 1) - Q - 6 * s.one
    e = Form() if dim else 54 * s.var("four", "frame", "u", 2, 1)
    s.pos.append(
        180000 * X - 54000 * (D + 2 * C) - 40500 * Q
        + 1451277 * s.one + 1250 * h6 - 40500 * e
    )
