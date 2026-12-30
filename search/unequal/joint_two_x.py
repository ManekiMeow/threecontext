"""Maximum four, twos only out of the eleven. See JOINT_LOW.md."""

import joint_five as a
import joint_low
import joint_six as j
import joint_triples_threshold as threshold
import joint_triples_two
import joint_triples_witness as witness
import joint_two_cells


def profiles():
    return a.joint_catalog.prune(
        {
            p
            for p in joint_low.domain()
            if all(o[0] == 11 or min(d) > 2 for o, d in a.joint_catalog.marks(p))
        }
    )


def enough_room(profile):
    """Common neighbors starting in a ten each need at least three positions."""
    order, target, _, cells = profile
    if not target:
        for i, other in [(1, 2), (2, 1)]:
            k = cells[i][2]
            if k and order[other] - sum(cells[other]) < 3 - int(order[i] == 11) + int(
                k > 1
            ):
                return False
    return True


def reduced():
    return a.joint_catalog.prune({p for p in profiles() if enough_room(p)})


def base(*, balanced=False):
    rows = reduced() if balanced else profiles()
    s = a.joint.extend(a.joint.build(a.A, rows, twice=True, star=True), 2, 4)
    a.joint_refine.apply(s, "full")
    a.joint_population.apply(s, "full")
    a.joint_covariance.apply(s, "full")
    a.joint_screen.apply(s, 2, 4)
    s.dedup()
    a.joint_strength.apply(s)
    a.joint_neighbor_projection.apply(s, threshold=3)
    a.joint_frame.apply(s)
    a.joint_neighbor_frame.apply(s, threshold=3)
    a.joint_neighbor_root.apply(s, threshold=3, augment=False)
    a.joint_split.apply(s)
    s.dedup()
    a.tt_high_residual.apply(s, complement=True)
    s.dedup()
    a.joint_rectangles.apply(s, "deficit")
    a.joint_rectangles.split(s)
    a.joint_rectangle_cov.apply(s, mode="joint")
    a.joint_residual.apply(s)
    s.dedup()
    a.terminal_tests(s, flow=True)
    a.joint_capacity.apply(s)
    a.joint_angles.apply(s)
    simple = a.joint_simplex.apply(s)
    extra = a.joint_simplex_two.apply(s, simple)
    a.joint_simplex_energy.apply(s, simple, extra)
    a.joint_edge_totals.apply(s)
    a.joint_limits.apply(s, sign_gap=False)
    a.joint_squares.apply(s)
    s.dedup()
    n = len(s.ids)
    a.paths(s)
    a.frames(s)
    j.joint_triples_cycles.apply(s)
    j.joint_triples.apply(s)
    j.joint_defect_pair.apply(s)
    j.review_joint_total.apply(s)
    j.joint_list_variance.apply(s)
    j.joint_list_balance.apply(s)
    j.joint_triples_private.apply(s)
    threshold.apply(s)
    witness.apply(s)
    joint_triples_two.apply(s)
    joint_two_cells.apply(s)
    joint_low.weights(s)
    joint_low.direction_caps(s)
    if balanced:
        import joint_endpoint

        joint_endpoint.apply(s)
        joint_low.weights(s, upper_only=True)
    if n != len(s.ids):
        raise ValueError("unmatched variable")
    s.dedup()
    return s


def hub():
    """Add the centered neighbor and whole-class Gram conditions."""
    import joint_hub

    s = base(balanced=True)
    joint_hub.reduced(s)
    s.dedup()
    return s
