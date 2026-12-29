"""Additional necessary two-column tests for the joint model.

Call apply(s) after joint_incidence, joint_covariance, joint_swapped and
joint_rectangle_cov (joint mode). No dimension or degree hypothesis.
See JOINT_REVIEW_DEFECT.md. No certificate is assumed to use these optional tests.
"""

from joint_covariance import moment
from joint_density import key
from joint_spectral import degrees, root
from unequal import total


def defect(s, o, d):
    """Difference Grams over B neighbors of a fixed root, then the complement."""
    v = s.views[o]
    m, b = d[0], o[1]
    T, _, R = s.incidence_parts[o, d]
    edge = [p for p in v.rows(1, d) if p.edges]
    nonedge = [p for p in v.rows(1, d) if not p.edges]
    q = b * total(moment(s, o, p, True) for p in edge)
    q0 = b * total(moment(s, o, p, True) for p in nonedge)
    x = s.var("rect_mix", o, d)
    y = b * total(s.var("path_edge", key(v, p)) for p in edge)
    # Gram of the two state coefficients multiplied by 100.
    proj = [
        [root(s, o, d, "mass2"), root(s, o, d, "y")],
        [root(s, o, d, "y"), root(s, o, d, "second")],
    ]
    # Sum of the state Grams for the separate neighbor slots.
    single = [[q, x], [x, y]]

    def build(scale):
        out = []
        for i, k in enumerate((1, 3)):
            row = []
            for j, l in enumerate((1, 3)):
                # C_S = m times the slot sum minus the Gram of the sums.
                u = m * (T[k][l] - 9 * single[i][j]) - R[k, l]
                if scale:
                    t = m * (T[k][l] - single[i][j]) - T[k][l] + proj[i][j]
                    u = (b - 9) * t - u
                row.append(u)
            out.append(row)
        return out

    other = 100 * root(s, o, d, "r") - T[1][1]
    c = (b - m) * (other - 9 * q0) - R[1, 1]
    h = (b - m) * (other - q0) - T[1][1] + proj[0][0]
    return (build(False), build(True)), (c, (b - 9) * h - c)


def apply(s):
    n = len(s.ids)
    output = {}
    for o, v in s.views.items():
        for d in degrees(v):
            blocks, slacks = defect(s, o, d)
            output[o, d] = (blocks, slacks)
            s.blocks.extend(blocks)
            s.pos.extend(slacks)
    if n != len(s.ids):
        raise ValueError("Install the joint model with rectangle covariance first")
    return output
