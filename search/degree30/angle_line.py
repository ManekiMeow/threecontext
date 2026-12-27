"""A simultaneous constraint on the unmarked spectrum and every pair angle."""

from model import Form


def apply(s, *, dim=False):
    """Call after sign_kernel and angle_measures. All rows have integer coefficients."""

    def moment(j, side):
        return (18 * 2**j) * s.var("four", "frame", "u", side, j)

    unit = s.one
    Q = 32 * s.var("four", "sum", "Q")
    mu1 = 10 * s.var("four", "principal", "mu", 1)
    e = Form() if dim else 54 * s.var("four", "frame", "u", 2, 1)
    z = 5 * (moment(3, 1) - moment(3, 0))  # 60 times z
    H = 60 * mu1 - 10 * Q - 60 * unit + 84 * e  # 60 times (1/4 - q + 7e/5)
    s.pos.extend(
        [
            H - z,
            2 * H + 5 * z,
            120 * unit + 4 * H + 12 * z - 60 * (moment(4, 0) + moment(4, 1)),
            120 * unit + 12 * H + 28 * z - 60 * (moment(6, 0) + moment(6, 1)),
            60 * unit + 17 * H + 48 * z - 60 * moment(7, 1),
        ]
    )
