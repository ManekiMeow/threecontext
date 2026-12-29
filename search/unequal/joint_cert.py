"""Rebuild and verify integer separators for the joint model. No optimizer needed."""

import gzip
import json
from pathlib import Path

import joint
from joint_spectral import root
from unequal import total
from verify import verify

HERE = Path(__file__).parent
A = (10, 10, 11)
C = (11, 10, 10)


def count(s, o, predicate):
    return o[0] * total(
        root(s, o, d, "r") for d in sorted({p.degree() for p in s.views[o].rows(0)}) if predicate(d)
    )


def strengthen(s, split=False):
    """The stronger conditions using all six previous results."""
    import joint_neighbor_frame
    import joint_squares
    import joint_neighbor_root
    import joint_split
    import tt_high_residual
    import joint_rectangles

    joint_neighbor_frame.apply(s, lift=True)
    joint_squares.apply(s, selected=True, full=True)
    joint_neighbor_root.apply(s)
    joint_split.apply(s)
    s.dedup()
    tt_high_residual.apply(s, complement=True)
    s.dedup()
    joint_rectangles.apply(s)
    if split:
        import joint_rectangle_cov
        import joint_correlation
        import joint_residual

        joint_rectangles.split(s)
        joint_rectangle_cov.apply(s, mode="joint")
        joint_correlation.apply(s)
        joint_residual.apply(s)
        s.dedup()
    else:
        # Keep both tip weights also when the two endpoint sizes agree.
        joint_rectangles._panel(s, C, 1, "w")


def unit_rows(s, *, cross=False):
    """Bound unscaled word and incidence coordinates directly by one."""
    from unequal import Form

    cols = sorted(j for k, j in s.ids.items() if k[:2] == ("spectral", "word") or k[0] == "inc_A")
    if cross:
        cols.extend(sorted(j for k, j in s.ids.items() if len(k) == 4 and k[2] == "cross"))
    for j in cols:
        x = Form({j: 1})
        s.pos.extend([s.one - x, s.one + x])
    s.unit_cols = cols


def spectral_cap(s):
    """Use the dispersion bound and the unrestricted two-tens inequalities."""
    import joint_angles

    joint_angles.apply(s)
    s.pos.append(23 * s.one - 5 * joint_angles.dispersion(s, A))
    joint_angles.localize(s, (10, 10), 79, 100)


def terminal_tests(s, flow):
    import joint_corr_any
    import joint_terminal
    import joint_terminal_projection
    import joint_scatter

    joint_corr_any.apply(s)
    joint_terminal.apply(s)
    joint_terminal_projection.apply(s, mode="degree")
    joint_scatter.apply(s, flow=flow, z=flow, compact=not flow)


def final_counts(s, *, cap=False):
    """Use the first fourteen tests and optionally U <= 33."""
    import joint_inventory as iv
    import joint_edge_totals
    import joint_marked_population
    import joint_degree_lists
    from joint_population import rows

    terminal_tests(s, flow=True)
    inventories = [
        n
        for n in iv.inventories(qmin=13, qmax=14)
        if not (n[3] + n[7] + n[11]) and (not cap or n[2] <= 3)
    ]
    iv._couple(s, rows(s)[0], inventories, True)
    joint_edge_totals.apply(s, mode="full")
    joint_marked_population.apply(s)
    spectral_cap(s)
    joint_degree_lists.apply(s)
    s.dedup()
    unit_rows(s, cross=True)


def test(name):
    if name in ("min13", "sum14"):
        s = early("sum16", omit44=(10, 11))
        q = s.pos.pop() + 16 * s.one
        final_counts(s, cap=name == "sum14")
        s.pos.append(13 * s.one - q if name == "min13" else q - 14 * s.one)
        return s

    if name == "tt34":
        import joint_inventory
        import joint_edge_totals
        import joint_inventory_cov

        s = early("sum16", omit44=(11,))
        s.pos.pop()
        terminal_tests(s, flow=True)
        joint_inventory.apply(s, qmin=13, marked=True)
        joint_edge_totals.apply(s, mode="full")
        joint_inventory_cov.apply(s)
        spectral_cap(s)
        s.dedup()
        unit_rows(s, cross=True)
        s.pos.append(count(s, A, lambda d: d[0] == 4) - 4 * s.one)
        return s

    if name == "no_a44":
        import joint_inventory
        import joint_inventory_cov

        s = early("sum16", omit44=(11,))
        s.pos.pop()
        terminal_tests(s, flow=False)
        joint_inventory.apply(s, qmin=12)
        joint_inventory_cov.apply(s)
        spectral_cap(s)
        s.dedup()
        unit_rows(s, cross=True)
        s.pos.append(2 * count(s, A, lambda d: d == (4, 4)) - s.one)
        return s

    if name in ("no_c44", "min12", "sum15"):
        import joint_inventory

        s = test("sum16")
        q = s.pos.pop() + 16 * s.one
        terminal_tests(s, flow=name != "min12")
        joint_inventory.apply(s, qmin=10 if name == "no_c44" else 12)
        if name == "sum15":
            spectral_cap(s)
        s.dedup()
        unit_rows(s, cross=name != "no_c44")
        if name == "no_c44":
            s.pos.append(count(s, C, lambda d: d == (4, 4)) - s.one)
        elif name == "min12":
            s.pos.append(12 * s.one - q)
        else:
            s.pos.append(q - 15 * s.one)
        return s

    if name == "disp":
        import joint_angles

        s = test("sum16")
        s.pos.pop()
        s.pos.append(5 * joint_angles.dispersion(s, A) - 23 * s.one)
        return s

    if name == "min11":
        import joint_corr_any
        import joint_terminal
        import joint_scatter

        s = test("sum16")
        q = s.pos.pop() + 16 * s.one
        joint_corr_any.apply(s)
        joint_terminal.apply(s)
        joint_scatter.apply(s)
        s.dedup()
        s.pos.append(11 * s.one - q)
        return s

    return early(name)


def early(name, omit44=()):
    s = joint.problem(
        A,
        3,
        4,
        refine="full",
        covariance="full",
        screen=name in ("sum20", "sum16"),
        omit44=omit44,
    )
    if name in ("a44", "cycles3", "sum20", "sum16"):
        import joint_strength
        import joint_range
        import joint_quotient
        import joint_neighbors

        joint_strength.apply(s)
        joint_range.apply(s)
        joint_quotient.apply(s)
        joint_neighbors.apply(s)
        if name == "a44":
            s.pos.append(2 * count(s, A, lambda d: d == (4, 4)) - 4 * s.one)
        else:
            import joint_neighbor_projection
            import joint_frame
            import joint_neighbor_center
            import joint_cycles

            joint_neighbors.weighted(s)
            joint_neighbor_projection.apply(s, quotient=True)
            joint_frame.apply(s)
            joint_neighbor_center.apply(s)
            joint_cycles.apply(s)
            if name in ("sum20", "sum16"):
                strengthen(s, split=name == "sum16")
                fours = count(s, A, lambda d: d[0] == 4) + count(s, A, lambda d: d[1] == 4)
                s.pos.append(2 * fours - int(name[3:]) * s.one)
                return s
            selected = 90 * total(
                p.r for p in s.views[A].rows(0) if p.counts[1][2] == p.counts[2][2] == 3
            )
            s.pos.append(selected - 3 * s.one)
        return s
    if name == "c44":
        s.pos.append(count(s, C, lambda d: d == (4, 4)) - 2 * s.one)
    elif name == "tt31":
        s.pos.append(s.one - count(s, A, lambda d: d[0] == 4))
    elif name == "mixed72":
        s.pos.append(count(s, A, lambda d: d[1] == 4) - 6 * s.one)
    elif name == "tt36":
        s.pos.append(count(s, A, lambda d: d[0] == 4) - 6 * s.one)
    else:
        raise ValueError(name)
    return s


def path(name):
    return HERE / f"joint_{name}.json.gz"


def check(name):
    s = test(name)
    with gzip.open(path(name), "rt") as f:
        cert = json.load(f)
    print(name, flush=True)
    verify(s, cert)


if __name__ == "__main__":
    check("c44")
    check("tt36")
    check("tt31")
    check("mixed72")
    check("a44")
    check("cycles3")
    check("sum20")
    check("sum16")
    check("min11")
    check("disp")
    check("no_c44")
    check("min12")
    check("sum15")
    check("no_a44")
    check("tt34")
    check("min13")
    check("sum14")
