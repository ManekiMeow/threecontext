"""Linear consequences of the four-value bound (note 131), dimension 19 only."""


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
