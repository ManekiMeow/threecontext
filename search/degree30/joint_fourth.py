"""One universal row from the fourth moment and the angle cost."""


def apply(s, *, dim=False):
    """Call after sign_kernel when dim=False, or after coupled when dim=True."""
    D, C, Q = [32 * s.var("four", "sum", c) for c in "DCQ"]
    row = 28775 * s.one - 680 * D - 1280 * C - 816 * Q
    if not dim:
        # x=3+s on marked S-eigenvalues. 4 Delta=sum(6x-x^2).
        first = 54 * s.var("four", "frame", "u", 2, 1)
        second = 162 * s.var("four", "frame", "u", 2, 2)
        row = row - 120 * (6 * first - second)
    s.pos.append(row)
