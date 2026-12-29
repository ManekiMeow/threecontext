"""Optional solver runs on restricted degree ranges. Only checked duals are saved."""

import argparse
import gzip
import json
from pathlib import Path

from profiles import CASES, catalog
from unequal import build
from verify import verify


def attempt(s, verbose):
    import generate_projections as gp
    from unittest.mock import patch

    orig = gp.solve

    def track(*args, **kwargs):
        ans = orig(*args, **kwargs, options={"verbose": verbose})
        print(
            ans.status,
            ans.obj_val,
            ans.obj_val_dual,
            ans.r_prim,
            ans.r_dual,
            ans.solve_time,
            flush=True,
        )
        return ans

    with patch.object(gp, "solve", track):
        return gp.generate(s, check=verify)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "case", type=int, choices=range(len(CASES)), help=str(dict(enumerate(CASES)))
    )
    parser.add_argument("lo", type=int)
    parser.add_argument("hi", type=int)
    parser.add_argument("--raw", action="store_true", help="use actual supports without minimality")
    parser.add_argument("--uniform", action="store_true", help="fix p=1/size in each context")
    parser.add_argument(
        "--local", action="store_true", help="first verify and remove uniform pair exclusions"
    )
    parser.add_argument(
        "--star", action="store_true", help="add conditional edge, leaf and distance rows"
    )
    parser.add_argument("--twice", action="store_true", help="add second projections")
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument("--build", action="store_true", help="skip the numerical solve")
    parser.add_argument("--out", type=Path, help="new .json.gz file for a verified certificate")
    args = parser.parse_args()
    shape = CASES[args.case]
    if not 1 <= args.lo <= args.hi <= 12:
        parser.error("require 1 <= lo <= hi <= 12")
    records = catalog(shape, args.lo, args.hi, not args.raw, args.uniform)
    if args.local:
        from local import check, FILES

        if not (args.uniform and not args.raw and shape in FILES):
            parser.error("--local requires uniform maximal profiles in an unequal case")
        records &= check(shape)
    s = build(shape, records, args.uniform, args.twice, args.star)
    print(
        shape, len(s.ids), len(s.eq), len(s.pos), len(s.blocks), max(map(len, s.blocks)), flush=True
    )
    if args.build:
        return
    try:
        cert = attempt(s, args.verbose)
    except ValueError as exc:
        if str(exc) not in ("no candidate separator", "no strict separation"):
            raise
        raise SystemExit(f"No verified exclusion ({exc}).")
    if args.out:
        with gzip.open(args.out, "xt") as f:
            json.dump(cert, f, separators=(",", ":"))


if __name__ == "__main__":
    main()
