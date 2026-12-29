"""Append linear or stronger Gram versions of the overlap/angle slopes.
Q counts both directions. C,D,X here must be the true trace variables.
If C or X is unavailable, the linear inequalities only require a
lower estimate of D and a true Q. Integer entries, no auxiliary variables.
"""

from fractions import Fraction as F
from math import lcm

from model import Form


def apply(s, D, Q, dim=False, C=None, X=None):
    e = s.one
    s.pos.extend([4 * Q - 69 * e - 8 * D, 64 * e - Q - 32 * D])
    if dim:
        s.pos.append(44 * Q - 869 * e - 8 * D)
    if C is None:
        return
    M = 16 * Q + 12 * e - 32 * (D + C)
    t = 4 * Q - 78 * e
    r = 6 * e - 3 * t
    s.pos.append(8 * (18 * e + 2 * t - 16 * D) - M)
    s.pos.append(64 * (64 * e - Q - 32 * D) - M)  # 16D+M/128 <= (64-Q)/2
    if dim:
        s.pos.append(30000 * (22 * t - 22 * e - 16 * D) - 239 * M)
    if X is None:
        return
    h = 16 * (D + 2 * C) - 4 * Q - 228 * e - 3 * r
    f = 2 * (160 * X - 16 * (D + 2 * C) + 8 * Q - 207 * e) - 3 * h
    # m_4=h, m_5=f. tr S L = -M/2, tr S^2 L = -4r + 2f/5.
    Z = 20 * r - 2 * f
    a = 8 * (18 * e + 2 * t - 16 * D) - M
    p = -35 * M
    q = -105 * M - 14 * Z
    s.blocks.append([[3780 * e, 70 * t, p], [70 * t, 420 * e, q], [p, q, 180 * a]])
    if not dim:
        return
    m = [18 * e, Form(), t, r, h, f]
    # Three d19 bounds. Weights alpha=1/8+bs, w=2/15+cs
    for k, rho in [(F(0), F(221, 8640)), (F(22), F(239, 30000)), (F(-1, 8), F(1, 128))]:
        b = (11 - k) / 216
        c = F(-4, 45) if k == 22 else F(4, 45)
        d = lcm(10 * c.denominator, 120, 8, b.denominator, k.denominator, rho.denominator)
        w = [(2 * d // 15) * m[i] + int(c * d) * m[i + 1] for i in range(3)]
        g = [(d // 8) * m[i] + int(b * d) * m[i + 1] for i in range(5)]
        p = int(-c * d / 2) * M
        q = -(d // 15) * M - int(c * d / 5) * Z
        u, v = g[1] - g[3], g[2] - g[4]
        z = Form()
        a = d * (22 * e - 16 * D) + int(k * d) * (t - 2 * e) - int(rho * d) * M
        s.blocks.append(
            [
                [w[0], w[1], z, z, p],
                [w[1], w[2], z, z, q],
                [z, z, g[0], g[1], u],
                [z, z, g[1], g[2], v],
                [p, q, u, v, a],
            ]
        )
