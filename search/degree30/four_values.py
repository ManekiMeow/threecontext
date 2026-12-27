"""Linear consequences of the four-value bound (note 131), dimension 19 and arbitrary dimension (note 136)."""


def apply(s):
    """Call after sign_kernel and angle_measures, with no marked dimensions."""

    def moment(j, sign):
        return (18 * 2**j) * s.var("four", "frame", "u", sign, j)

    e = s.one
    Q = 32 * s.var("four", "sum", "Q")
    x = Q - 20 * e
    h6 = 60 * s.var("four", "principal", "mu", 1) - Q - 6 * e
    m4, m6 = [moment(j, 0) + moment(j, 1) for j in (4, 6)]
    s.pos.extend(
        [
            24 * e + 8 * h6 + 135 * x - 12 * m4,
            2 * e + 3 * h6 + 30 * x - m6,
            3 * e + 16 * h6 + 150 * x - 3 * moment(7, 1),
        ]
    )


def marked(s):
    """Note 136, after the unrestricted sign and angle measures."""
    from math import comb

    from model import total

    def unmarked(j, sign):
        return (18 * 2**j) * s.var("four", "frame", "u", sign, j)

    def extra(j):
        return (18 * 3**j) * s.var("four", "frame", "u", 2, j)

    def correction(j):
        return total(comb(j, k) * (-3)**(j-k) * extra(k) for k in range(1, j+1))

    unit = s.one
    Q = 32 * s.var("four", "sum", "Q")
    x = Q - 20 * unit
    z12 = unmarked(3, 1) - unmarked(3, 0)
    h6 = 60 * s.var("four", "principal", "mu", 1) - Q - 6 * unit
    e = extra(1)
    m4, m6 = [unmarked(j, 0) + unmarked(j, 1) for j in (4, 6)]
    s.pos.extend([
        48 * (2 * unit - m4 + 32 * e) + 32 * h6 + 45 * z12,
        2 * (2 * unit - m6 + 125 * e) + 6 * h6 + 5 * z12,
        6 * (unit - unmarked(7, 1) + 300 * e) + 32 * h6 + 25 * z12,
        12 * (2 * unit - m4 - correction(4) - 16 * e) + 8 * h6 + 135 * x,
        2 * unit - m6 - correction(6) - 295 * e + 3 * h6 + 30 * x,
    ])
