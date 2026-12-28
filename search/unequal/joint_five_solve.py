"""Numerical proposals only. The integer checker always decides success."""

import gzip
import json
from pathlib import Path
import numpy as np
import joint_five
from joint_five_check import counts, parse, finish, check
from joint_solve import solve, round_dual
from joint_five_polish import polish


def main():
    p = parse()
    p.description = __doc__
    p.add_argument("--diagonal", action="store_true", help="omit two-column cuts")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--load", type=Path, help="Reuse a numerical proposal")
    p.add_argument("--save", type=Path, help="Save a numerical proposal before polishing")
    p.add_argument("--out", type=Path, help="Write an integer certificate after exact verification")
    args = p.parse_args()
    s = joint_five.model(args.case, counts(args), args.edges, unit=False)
    if args.load:
        with np.load(args.load, allow_pickle=False) as data:
            dual = dict(data)
    else:
        dual = solve(s, {}, eps=0, shift=True, threads=args.threads)
    if args.save:
        with args.save.open("xb") as f:
            np.savez(f, **dual)
    joint_five.unit_rows(s, cross=True)
    finish(s, args)
    if hasattr(s, "unit_cols"):
        del s.unit_cols
    dual["yp"] = np.pad(dual["yp"], (0, len(s.pos) - len(dual["yp"])))
    polish(s, dual, intervals=args.intervals, pairs=not args.diagonal)
    cert = round_dual(s, dual, 10**14, target=False)
    check(s, cert, args)
    if args.out:
        with args.out.open("xb") as f:
            f.write(gzip.compress(json.dumps(cert, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    main()
