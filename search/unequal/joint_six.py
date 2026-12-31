"""Simultaneous test for one through four sixes in (10,10,11). See JOINT_SIX.md."""

import argparse
import gzip
import json
from pathlib import Path

import joint
import joint_angles
import joint_corr_any
import joint_covariance
import joint_defect_pair
import joint_edge_totals
import joint_five_marks
import joint_high
import joint_limits
import joint_list_balance
import joint_list_variance
import joint_screen
import joint_triples
import joint_triples_amplitude
import joint_triples_cover
import joint_triples_cycles
import joint_triples_outside
import joint_triples_packing
import joint_triples_paths
import joint_triples_private
import joint_triples_stars
import review_joint_total
from joint_catalog import marks, prune
from joint_cert import A
from joint_spectral import degrees
from unequal import total


def profiles():
    """A six starting in the eleven is unique across both directions."""
    return prune(
        {
            p
            for p in joint_screen.screened(3, 6)
            if sum(o[0] == 11 and max(d) == 6 for o, d in marks(p)) <= 1
        }
    )


def root_weights(s):
    """Use e-1 and 4-e on all seven root marks where available."""

    def classify(o, d):
        return "E" if max(d) == 6 else ""

    for o, v in s.views.items():
        for d in degrees(v):
            if (o, d) > ((o[0], o[2], o[1]), d[::-1]):
                continue
            for sign, k in ((1, 1), (-1, 4)):
                w = joint_five_marks._weights(s, o, d, "E", {"E": k}, classify)["E"]
                values = [None if x is None else sign * x for x in w]
                joint_five_marks._positive(s, o, d, values)


def amplitude(s):
    """Group each type of column by its degree towards C."""
    for o in sorted(s.views):
        labels, tags, _, b = joint_triples_amplitude.matrix(s, o)
        groups = {}
        keys = (
            (kind, d[1])
            for kind, data in enumerate((labels, labels, tags))
            for d in data
        )
        for j, key in enumerate(keys):
            groups.setdefault(key, []).append(j)
        s.blocks.append(
            [
                [total(b[i][j] for i in I for j in J) for J in groups.values()]
                for I in groups.values()
            ]
        )


def common(rows, lo, hi, mode):
    """Terms used in both JOINT_SIX and JOINT_LOW, before the specialized tests."""
    s = joint.extend(joint.build(A, rows, twice=True, star=True), lo, hi)
    if mode is not None:
        joint_covariance.apply(s, mode)
        joint_screen.apply(s, lo, hi)
        joint_edge_totals.apply(s)
        s.dedup()
    n = len(s.ids)
    joint_angles.apply(s)
    joint_corr_any.apply(s)
    joint_limits.apply(s, sign_gap=False)
    joint_defect_pair.apply(s)
    joint_triples_cycles.apply(s)
    joint_triples.apply(s)
    joint_triples_stars.apply(s)
    joint_triples_outside.apply(s)
    review_joint_total.apply(s)
    joint_list_variance.apply(s)
    joint_list_balance.apply(s)
    joint_triples_private.apply(s)
    joint_triples_paths.apply(s)
    if n != len(s.ids):
        raise ValueError("unmatched variable")
    return s


def binary_weights(s):
    """Condition on whether the eleven has a six, retaining available projections."""

    def classify(o, d):
        return "C" if o[0] == 11 and max(d) == 6 else ""

    for o, v in s.views.items():
        for d in degrees(v):
            if (o, d) > ((o[0], o[2], o[1]), d[::-1]):
                continue
            for sign, k in ((1, 0), (-1, 1)):
                w = joint_five_marks._weights(s, o, d, "C", {"C": k}, classify)["C"]
                joint_five_marks._positive(
                    s, o, d, [None if z is None else sign * z for z in w]
                )


def base(*, witness=False, rows=None):
    s = common(
        profiles() if rows is None else rows, 3, 6, "side" if witness else "full"
    )
    n = len(s.ids)
    joint_triples_packing.apply(s)
    joint_triples_cover.apply(s, partner=True)
    if witness:
        joint_triples_amplitude.apply(s)
    else:
        amplitude(s)
    joint_high.moments(s)
    root_weights(s)
    if witness:
        import joint_triples_threshold
        import joint_triples_witness

        joint_triples_threshold.apply(s)
        joint_triples_witness.apply(s)
        binary_weights(s)
    if n != len(s.ids):
        raise ValueError("unmatched variable")
    s.dedup()
    return s


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--only-eleven",
        action="store_true",
        help="all degrees at least three, with the only six starting in the eleven",
    )
    mode.add_argument(
        "--sectors",
        action="store_true",
        help="list model in a basis adapted to the orthogonal subspaces",
    )
    mode.add_argument(
        "--lists",
        action="store_true",
        help="six-degree model with the new list restrictions",
    )
    mode.add_argument(
        "--hub",
        action="store_true",
        help="twos in the eleven with centered neighbor sums",
    )
    mode.add_argument(
        "--balanced",
        action="store_true",
        help="twos in the eleven with endpoint balances",
    )
    mode.add_argument(
        "--two-x", action="store_true", help="maximum four, twos only out of the eleven"
    )
    mode.add_argument(
        "--frames", action="store_true", help="matched model with class projections"
    )
    mode.add_argument(
        "--matched",
        action="store_true",
        help="maximum four with degree-two pair matching",
    )
    mode.add_argument(
        "--witness", action="store_true", help="test the alternative six model"
    )
    mode.add_argument(
        "--low", action="store_true", help="test all degrees two to four instead"
    )
    parser.add_argument("--file", type=Path)
    parser.add_argument("--compare", action="store_true")
    args = parser.parse_args()
    if not __debug__ or (args.compare and not args.file):
        parser.error("enable assertions and supply a file for comparison")
    if args.only_eleven:
        import joint_one

        s = joint_one.base()
    elif args.lists or args.sectors:
        import joint_six_profile

        s = joint_six_profile.base(sectors=args.sectors)
    elif args.two_x or args.balanced or args.hub:
        import joint_two_x

        s = joint_two_x.hub() if args.hub else joint_two_x.base(balanced=args.balanced)
    elif args.low or args.matched or args.frames:
        import joint_low

        s = joint_low.frames() if args.frames else joint_low.base(matched=args.matched)
    else:
        s = base(witness=args.witness)
    joint_high.finish(s)
    print(
        len(s.ids),
        "coordinates,",
        len(s.eq),
        "equations,",
        len(s.pos),
        "inequalities,",
        len(s.blocks),
        "Gram blocks",
    )
    if args.file:
        from audit_five import replay, unique
        from joint_five_check import verify

        with gzip.open(args.file, "rt") as file:
            cert = json.load(file, object_pairs_hook=unique)
        upper = verify(s, cert)
        if args.compare:
            *_, other = replay(s, cert, compare=True)
            if upper != other:
                raise ValueError("integer upper bounds disagree")
            print(
                "All residual coefficients, interval endpoints and the final bound agree."
            )


if __name__ == "__main__":
    main()
