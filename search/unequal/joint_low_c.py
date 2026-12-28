"""Count low events in the eleven when the tens have only threes and fours."""

import gzip
import json

import joint
import joint_angles
import joint_capacity
import joint_catalog
import joint_correlation
import joint_covariance
import joint_frame
import joint_neighbor_center
import joint_neighbor_frame
import joint_neighbor_projection
import joint_neighbor_root
import joint_neighbors
import joint_population
import joint_quotient
import joint_rectangle_cov
import joint_rectangles
import joint_refine
import joint_residual
import joint_screen
import joint_split
import joint_squares
import joint_strength
import tt_high_residual
from joint_cert import count, A, C, terminal_tests, unit_rows, path
from verify import verify


def degree_model():
    rows = joint_catalog.prune(
        {
            r
            for r in joint_screen.screened(2, 4)
            if all(o[0] != 10 or min(d) >= 3 for o, d in joint_catalog.marks(r))
        }
    )
    s = joint.extend(joint.build(A, rows, twice=True, star=True), 2, 4)
    joint_refine.apply(s, "full")
    joint_population.apply(s, "full")
    joint_covariance.apply(s, "full")
    joint_screen.apply(s, 2, 4)
    s.dedup()
    joint_strength.apply(s)
    joint_quotient.apply(s)
    joint_neighbors.apply(s)
    joint_neighbors.weighted(s)
    joint_neighbor_projection.apply(s, quotient=True)
    joint_frame.apply(s)
    joint_neighbor_center.apply(s)
    joint_neighbor_frame.apply(s, lift=True)
    joint_squares.apply(s)
    joint_neighbor_root.apply(s)
    joint_split.apply(s)
    s.dedup()
    tt_high_residual.apply(s, complement=True)
    s.dedup()
    joint_rectangles.apply(s, "deficit")
    joint_rectangles.split(s)
    joint_rectangle_cov.apply(s, mode="joint")
    joint_correlation.apply(s)
    joint_residual.apply(s)
    s.dedup()
    return s


def problem():
    s = degree_model()
    terminal_tests(s, flow=False)
    joint_capacity.apply(s)
    joint_angles.apply(s)
    s.pos.append(4 * s.one - count(s, C, lambda d: d == (4, 4)))
    s.dedup()
    unit_rows(s, cross=True)
    s.pos.append(count(s, C, lambda d: min(d) == 2) - 9 * s.one)
    return s


if __name__ == "__main__":
    with gzip.open(path("low_c"), "rt") as f:
        verify(problem(), json.load(f))
