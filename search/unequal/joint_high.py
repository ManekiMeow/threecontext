"""One joint test for all eight positive-excess cases. See JOINT_HIGH.md."""

import argparse
import gzip
import json
from pathlib import Path

import joint
import joint_angles
import joint_corr_any
import joint_defect_pair
import joint_five
import joint_limits
import joint_list_balance
import joint_list_variance
import joint_population
import joint_triples
import joint_triples_cycles
import joint_triples_outside
import joint_triples_stars
import review_joint_total
from joint_cert import A, unit_rows
from joint_screen import screened
from unequal import total


def moments(s):
    """Pointwise e >= 1 and e+f <= 4, marked by populations before averaging."""
    gram, centre = joint_population.rows(s)
    labels = sorted({i for i, j in centre})
    e = [(i, 0) for i in labels if max(i[1]) >= 6]
    f = [(i, 0) for i in labels if max(i[1]) >= 7]
    excess = e + f  # A seven occurs twice.

    def product(group, mark):
        return total(gram[j, mark] for j in group)

    for sign, group, cap in ((1, e, 1), (-1, excess, 4)):

        def slack(mark):
            return sign * (product(group, mark) - cap * gram[None, mark])

        s.pos.append(slack(None))
        for i in labels:
            n, t = slack((i, 0)), slack((i, 1))
            s.pos.extend((n, t, 10 * n - 9 * t))
    for group in (e, f, excess):
        first = product(group, None)
        second = total(product(group, k) for k in group)
        for k in range(1, 4):
            s.pos.append(second - (2 * k + 1) * first + k * (k + 1) * s.one)
    # (excess - 1)(4 - excess) >= 0.
    s.pos.append(5 * product(excess, None) - 4 * s.one - total(product(excess, k) for k in excess))


def base():
    """Assume minimum directed degree three and at least one degree six or more."""
    s = joint.extend(joint.build(A, screened(3, 7), twice=True, star=True), 3, 7)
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
    moments(s)
    if n != len(s.ids):
        raise ValueError("unmatched variable")
    s.dedup()
    return s


def finish(s):
    unit_rows(s, cross=True)
    joint_five.localize(s)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--file", type=Path, help="check the given integer certificate")
    p.add_argument("--compare", action="store_true", help="also compare independent arithmetic")
    args = p.parse_args()
    if not __debug__:
        p.error("run with assertions enabled")
    if args.compare and not args.file:
        p.error("--compare needs a certificate")
    s = base()
    finish(s)
    print("minimum degree 3, e >= 1, e+f <= 4, no fixed counts")
    print(len(s.ids), "coordinates,", len(s.eq), "equations,", len(s.pos), "inequalities,",
          len(s.blocks), "Gram blocks")
    if not args.file:
        return

    from audit_five import replay, unique
    from joint_five_check import verify

    with gzip.open(args.file, "rt") as file:
        cert = json.load(file, object_pairs_hook=unique)
    upper = verify(s, cert)
    if args.compare:
        *_, other = replay(s, cert, compare=True)
        if upper != other:
            raise ValueError("integer upper bounds disagree")
        print("All residual coefficients, interval endpoints and the final bound agree.")


if __name__ == "__main__":
    main()
