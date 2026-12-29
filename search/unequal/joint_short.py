"""Reduced chain for the three-or-four exclusion at 31 events."""

import gzip
import json

import joint
import joint_angles
import joint_capacity
import joint_correlation
import joint_degree_lists
import joint_edge_totals
import joint_frame
import joint_harmonic
import joint_inventory
import joint_limits
import joint_marked_population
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
from joint_cert import A, C, count, path, terminal_tests, test, unit_rows
from verify import verify


def populations(narrow=False):
    for u in range(8):
        for v in range(8 - u):
            for w in range(8 - u):
                n = (7 - u - v, 3 + v, u, 0, 7 - u - w, 3 + w, u, 0, 11 - v - w, w, v, 0)
                if min(n) < 0 or n > joint_inventory.reverse(n):
                    continue
                if not narrow or 13 <= 6 + 2 * u + v + w <= 14:
                    yield n


def model(label):
    if label in ("tt31", "disp", "min13", "sum14"):
        return test(label)
    initial = label == "short44"
    s = joint.problem(
        A, 3, 4, refine="full", covariance="full", screen=True, omit44=() if initial else (10, 11)
    )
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
    terminal_tests(s, flow=True)
    joint_capacity.apply(s)
    joint_angles.apply(s)
    base = joint_simplex.apply(s)
    extra = joint_simplex_two.apply(s, base)
    joint_simplex_energy.apply(s, base, extra)
    if initial:
        joint_edge_totals.apply(s)
    mixed_low_reverse.apply(s)
    joint_limits.apply(s, sign_gap=False)
    joint_harmonic.apply(s)
    joint_tensor.apply(s, "four")
    s.dedup()
    if not initial:
        choices = list(populations(label == "short34"))
        joint_inventory._couple(s, joint_population.rows(s)[0], choices, True)
        joint_edge_totals.apply(s, mode="full")
        joint_marked_population.apply(s)
        joint_degree_lists.apply(s)
        s.dedup()
    unit_rows(s, cross=True)
    u = count(s, A, lambda d: d[0] == 4)
    q = 2 * (u + count(s, A, lambda d: d[1] == 4))
    if initial:
        s.pos.append(
            2 * count(s, A, lambda d: d == (4, 4)) + count(s, C, lambda d: d == (4, 4)) - s.one
        )
    elif label == "short15":
        s.pos.append(q - 15 * s.one)
    elif label == "short12":
        s.pos.append(12 * s.one - q)
    elif label == "short34":
        s.pos.append(u - 4 * s.one)
    else:
        raise ValueError(label)
    return s


def run():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for label in ("short44", "short12", "short15", "short34", "tt31", "disp", "min13", "sum14"):
        print(label, flush=True)
        s = model(label)
        with gzip.open(path(label), "rt") as f:
            verify(s, json.load(f))
        del s


if __name__ == "__main__":
    run()
