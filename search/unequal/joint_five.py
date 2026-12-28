"""Directional degree-five models for (10,10,11). See PLAN31.md."""

from itertools import combinations
import joint_catalog
import joint_covariance
import joint_refine
import joint_screen
from joint_cert import A, terminal_tests, unit_rows
from unequal import total
import joint
import joint_angles
import joint_capacity
import joint_edge_totals
import joint_frame
import joint_harmonic
import joint_limits
import joint_neighbor_center
import joint_neighbor_frame
import joint_neighbor_projection
import joint_neighbor_root
import joint_neighbors
import joint_population
import joint_quotient
import joint_rectangle_cov
import joint_rectangles
import joint_residual
import joint_simplex
import joint_simplex_energy
import joint_simplex_two
import joint_split
import joint_squares
import joint_strength
import joint_tensor
import mixed_low_reverse
import tt_high_residual

CASES = ("X", "Y", "Z", "XY", "XZ", "YZ", "XYZ")


def families(o, d):
    if o[0] == 11:
        return "X" if 5 in d else ""
    b, c = d if o[1] == 10 else d[::-1]
    return ("Y" if c == 5 else "") + ("Z" if b == 5 else "")


def records(case):
    if case not in CASES + ("34", "YZ55", "XYZ55"):
        raise ValueError(case)
    rows = joint_screen.screened(3, 4 if case == "34" else 5)
    return joint_catalog.prune(
        {
            r
            for r in rows
            if all(allowed(case, o, d) for o, d in joint_catalog.marks(r))
        }
    )


def base(case):
    hi = 4 if case == "34" else 5
    s = joint.extend(joint.build(A, records(case), twice=True, star=True), 3, hi)
    joint_refine.apply(s, "full")
    joint_population.apply(s, "full")
    joint_covariance.apply(s, "full")
    joint_screen.apply(s, 3, hi)
    s.dedup()
    joint_strength.apply(s)
    joint_quotient.apply(s)
    joint_neighbors.apply(s)
    joint_neighbors.weighted(s)
    joint_neighbor_projection.apply(s, quotient=True)
    joint_frame.apply(s)
    joint_neighbor_center.apply(s)
    joint_neighbor_frame.apply(s, lift=True)
    joint_neighbor_root.apply(s)
    joint_split.apply(s)
    s.dedup()
    tt_high_residual.apply(s, complement=True)
    s.dedup()
    joint_rectangles.apply(s, "deficit")
    joint_rectangles.split(s)
    joint_rectangle_cov.apply(s, mode="joint")
    joint_residual.apply(s)
    s.dedup()
    terminal_tests(s, flow=True)
    joint_capacity.apply(s)
    joint_angles.apply(s)
    base = joint_simplex.apply(s)
    extra = joint_simplex_two.apply(s, base)
    joint_simplex_energy.apply(s, base, extra)
    joint_edge_totals.apply(s)
    mixed_low_reverse.apply(s)
    joint_limits.apply(s, sign_gap=False)
    joint_harmonic.apply(s)
    joint_tensor.apply(s, "four")
    s.dedup()
    if case != "34" and "Z" not in case:
        joint_squares.apply(s)
    return s


def presence(s, case, fixed=None, edges=None):
    """Use only the scalar population moments for the selected families."""
    fixed = {} if fixed is None else fixed
    if case not in CASES or any(
        g not in set(case) or type(k) is not int or not 1 <= k <= (11 if g == "X" else 20)
        for g, k in fixed.items()
    ):
        raise ValueError((case, fixed))
    if edges is not None and (type(edges) is not int or not 30 <= edges <= 50):
        raise ValueError(edges)
    gram, centre = joint_population.rows(s)
    labels = sorted({i for i, j in centre})
    groups = {g: [] for g in case}
    for i in labels:
        side, d = i
        o = (11, 10, 10) if side == 2 else A
        for g in families(o, d):
            groups[g].append((i, 0))

    def product(m, g):
        return total(gram[m, k] for k in groups[g])

    def add(g, m):
        num = fixed.get(g, 1)
        return product(m, g) - num * gram[m, None]

    for g in case:
        store = s.eq if g in fixed else s.pos
        store.append(add(g, None))
        for i in labels:
            n, t = add(g, (i, 0)), add(g, (i, 1))
            store.extend((n, t, 10 * n - 9 * t))
        num = product(None, g)
        square = total(product(k, g) for k in groups[g])
        for j in range(1, 11 if g == "X" else 20):
            s.pos.append(square - (2 * j + 1) * num + j * (j + 1) * s.one)
    for g, h in combinations(case, 2):
        s.pos.append(
            total(product(k, g) for k in groups[h]) - product(None, g) - product(None, h) + s.one
        )
    if edges is not None:
        for mark in [None] + [(i, b) for i in labels for b in (0, 1)]:
            s.eq.append(
                total(i[1][0] * gram[mark, (i, 0)] for i in labels if i[0] == 0)
                - edges * gram[mark, None]
            )
    s.dedup()


def model(case, fixed=None, edges=None, *, unit=True):
    if case == "34" and (fixed or edges is not None):
        raise ValueError("the 3–4 control has no counts fixed")
    s = base(case)
    if case != "34":
        presence(s, case.removesuffix("55"), fixed, edges)
    if unit:
        unit_rows(s, cross=True)
    return s


def localize(s, *, cycles=False):
    """Bound each indicated average by a constant times its own class frequency."""
    from joint_spectral import root
    from unequal import Form

    n = len(s.ids)
    caps = {"inc_A": 1, "simplex": 10, "simplex_energy": 10, "rect_mix": 4}
    for k, j in list(s.ids.items()):
        if k[:2] == ("spectral", "word"):
            o, d = k[2:4]
            cap = 1
        elif k[0] in caps:
            o, d = k[1:3]
            cap = caps[k[0]]
        else:
            continue
        u = cap * root(s, o, d, "r")
        x = Form({j: 1})
        s.pos.extend([u + x, u - x])
    if len(s.ids) != n:
        raise ValueError("unmatched root degree")
    # 1 ± x are still included, but they no longer end the list of inequalities.
    if hasattr(s, "unit_cols"):
        del s.unit_cols
    if cycles:
        import joint_triples_cycles

        joint_triples_cycles.apply(s)


def paths(s):
    """Additional triple, list and defect constraints using existing variables."""
    import joint_triples_amplitude
    import joint_triples_outside
    import joint_triples_stars
    import review_joint_defect

    n = len(s.ids)
    joint_triples_stars.apply(s)
    joint_triples_outside.apply(s)
    joint_triples_amplitude.apply(s)
    review_joint_defect.apply(s)
    if len(s.ids) != n:
        raise ValueError("unmatched path coordinate")


def frames(s):
    """Two projected lists and the four two-step paths at one root."""
    import joint_triples_paths
    import review_joint_frame

    n = len(s.ids)
    review_joint_frame.apply(s)
    joint_triples_paths.apply(s)
    if len(s.ids) != n:
        raise ValueError("unmatched frame coordinate")


def conditional(s, case, fixed=None, edges=None):
    """Retain the counts at each root and the forced triples in maximal extensions."""
    import joint_defect_pair
    import joint_five_marks
    import joint_triples_private
    import review_joint_total

    n = len(s.ids)
    joint_five_marks.apply(s, case.removesuffix("55"), fixed, edges)
    joint_triples_private.apply(s)
    review_joint_total.apply(s)
    joint_defect_pair.apply(s)
    if len(s.ids) != n:
        raise ValueError("unmatched conditional coordinate")


def coverage(s):
    """Match thresholds and witnesses and use the projected marked partner."""
    import joint_five_marks
    import joint_triples_threshold
    import joint_triples_witness
    import review_joint_wedge

    n = len(s.ids)
    joint_five_marks.contacts(s)
    joint_triples_threshold.apply(s)
    joint_triples_witness.apply(s)
    review_joint_wedge.apply(s)
    if len(s.ids) != n:
        raise ValueError("unmatched coverage coordinate")


def packing(s):
    """Use degree-three list packing and conditional second moments of the two marks."""
    import joint_triples_packing
    import review_joint_centered

    n = len(s.ids)
    joint_triples_packing.apply(s)
    review_joint_centered.apply(s)
    if len(s.ids) != n:
        raise ValueError("unmatched packing coordinate")


def transfer(s):
    """Couple path energies, missed four-cycles and centered labels across contexts."""
    import joint_path_energy
    import joint_triples_anchor
    import joint_triples_missed
    import review_joint_bessel
    import review_joint_contact

    n = len(s.ids)
    joint_path_energy.apply(s)
    joint_triples_anchor.apply(s)
    joint_triples_missed.apply(s)
    review_joint_bessel.apply(s)
    review_joint_contact.apply(s)
    if len(s.ids) != n:
        raise ValueError("unmatched transfer coordinate")


def allowed(case, o, d):
    """With suffix 55, a five in a ten requires a double five."""
    locations = families(o, d)
    if case.endswith("55") and o[0] == 10:
        return locations in ("", "YZ")
    return all(g in case for g in locations)
