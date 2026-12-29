"""Rebuild directional tests and check their integer certificates without numerical packages."""

import argparse
import gzip
import json
from pathlib import Path
import joint_five
from joint_intervals import Bounds
from verify import residual

HERE = Path(__file__).parent


def verify(s, cert, *, rounds=4):
    c, r = residual(s, cert)
    b = Bounds(s)
    b.refine(rounds)
    u = b.upper(r)
    if u is None:
        raise ValueError("unbounded residual")
    print(f"{len(s.ids)} variables, {len(s.blocks)} PSD blocks, {len(b.zeros())} forced zeros")
    print(f"2^{b.D.bit_length() - 1} times weighted sum <= {c * b.D} + {u} = {c * b.D + u}")
    if c * b.D + u >= 0:
        raise ValueError("no strict separation")
    return c * b.D + u


def parse():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", choices=("34", "YZ55", "XYZ55", *joint_five.CASES))
    p.add_argument("--edges", type=int)
    p.add_argument("--localize", action="store_true")
    p.add_argument("--cycles", action="store_true")
    p.add_argument("--triples", action="store_true")
    p.add_argument("--paths", action="store_true")
    p.add_argument("--frames", action="store_true")
    p.add_argument("--conditional", action="store_true")
    p.add_argument("--coverage", action="store_true")
    p.add_argument("--packing", action="store_true")
    p.add_argument("--transfer", action="store_true")
    p.add_argument("--variance", action="store_true")
    p.add_argument("--strata", action="store_true")
    p.add_argument("--means", action="store_true")
    p.add_argument("--list-frames", action="store_true")
    p.add_argument("--balance", action="store_true")
    p.add_argument("--intervals", action="store_true")
    for g in "XYZ":
        p.add_argument("--" + g, type=int)
    return p


def counts(args):
    return {g: getattr(args, g) for g in "XYZ" if getattr(args, g) is not None}


def finish(s, args):
    if args.localize:
        joint_five.localize(s, cycles=args.cycles)
    elif args.cycles:
        import joint_triples_cycles

        joint_triples_cycles.apply(s)
    units = len(s.pos) - 2 * int(args.cycles)
    if args.triples:
        import joint_triples

        joint_triples.apply(s)
    if args.paths:
        joint_five.paths(s)
    if args.frames:
        joint_five.frames(s)
    if args.conditional:
        joint_five.conditional(s, args.case, counts(args), args.edges)
    if args.coverage:
        joint_five.coverage(s)
    if args.packing:
        joint_five.packing(s)
    if args.transfer:
        joint_five.transfer(s)
    list_tests(s, args)
    return units


def list_tests(s, args):
    """Keep the same order of the extra rows for proposal and verification."""
    if args.variance:
        import joint_list_variance

        joint_list_variance.apply(s)
    if args.strata:
        import joint_list_variance

        joint_list_variance.split(s)
    if args.means:
        import joint_list_means

        joint_list_means.apply(s)
    if args.list_frames:
        import joint_list_frames

        joint_list_frames.apply(s)
    if args.balance:
        import joint_list_balance

        joint_list_balance.apply(s)


def check(s, cert, args):
    if args.intervals:
        verify(s, cert)
    else:
        import verify as basic

        basic.verify(s, cert)


def main():
    p = parse()
    p.add_argument("--file", type=Path)
    args = p.parse_args()
    file = args.file or (HERE / f"joint_five_{args.case}.json.gz")
    with gzip.open(file, "rt") as f:
        cert = json.load(f)
    s = joint_five.model(args.case, counts(args), args.edges)
    finish(s, args)
    check(s, cert, args)


if __name__ == "__main__":
    main()
