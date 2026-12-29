"""One exact bound allowing degree two, independently of the three-four exclusion."""

from joint_cert import count, A, C, unit_rows, path
import gzip
import json
import joint
import joint_strength
import joint_neighbors
import joint_neighbor_projection
import joint_frame
import joint_neighbor_center
from verify import verify


def problem():
    s = joint.problem(A, 2, 4, refine="full", covariance="full")
    joint_strength.apply(s)
    joint_neighbors.apply(s)
    joint_neighbors.weighted(s)
    joint_neighbor_projection.apply(s, threshold=4)
    joint_frame.apply(s)
    joint_neighbor_center.apply(s)
    unit_rows(s, cross=True)
    s.pos.append(count(s, C, lambda d: d == (4, 4)) - 5 * s.one)
    return s


if __name__ == "__main__":
    with gzip.open(path("max4"), "rt") as f:
        verify(problem(), json.load(f))
