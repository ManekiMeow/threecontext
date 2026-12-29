"""Assemble the joint GHZ relaxation in all three physical contexts."""

from itertools import permutations
from profiles import CASES
from joint_catalog import records
from unequal import build
import joint_counts
import joint_refine
import joint_population
import joint_covariance
import joint_density
import joint_middle
import joint_spectral
import joint_swapped
import joint_incidence


def extend(s, lo, hi, *, minimal=True, require_leaf=False, high=None):
    joint_counts.apply(s, lo, hi, minimal=minimal, require_leaf=require_leaf, high=high)
    joint_density.apply(s)
    joint_middle.apply(s)
    joint_spectral.apply(s)
    joint_spectral.rank_cut(s)
    joint_spectral.frame_cut(s)
    joint_swapped.apply(s)
    joint_incidence.apply(s)
    joint_spectral.pair_charge(s)
    s.dedup()
    return s


def problem(
    shape,
    lo,
    hi,
    *,
    require_leaf=False,
    high=None,
    refine=None,
    covariance=None,
    screen=False,
    omit44=(),
):
    if shape not in CASES or not 1 <= lo <= hi <= max(shape):
        raise ValueError("Check shape and degree interval")
    if require_leaf and lo > 1:
        raise ValueError("A required leaf must have degree one in some direction")
    if high is not None and (
        not any(o[:2] == high[:2] for o in permutations(shape)) or high[2] > hi
    ):
        raise ValueError("Check ordered sizes and degree threshold")
    if screen:
        import joint_screen

        if shape != joint_screen.SHAPE or not covariance:
            raise ValueError("Screening requires (10,10,11) and covariance")
        rows = joint_screen.screened(lo, hi)
    else:
        rows = records(shape, lo, hi)
    if omit44:
        from joint_catalog import prune, marks

        rows = prune(
            {r for r in rows if not any(o[0] in omit44 and d == (4, 4) for o, d in marks(r))}
        )
    s = extend(
        build(shape, rows, twice=True, star=True),
        lo,
        hi,
        require_leaf=require_leaf,
        high=high,
    )
    if refine:
        joint_refine.apply(s, refine)
    if covariance:
        joint_population.apply(s, covariance)
        joint_covariance.apply(s, covariance)
        if screen:
            joint_screen.apply(s, lo, hi)
        s.dedup()
    return s
