"""Numerical proposals only. The integer checker always decides success."""

import gzip
import json
from pathlib import Path
import numpy as np
import joint_five
from joint_five_check import counts, parse, finish, check
from joint_solve import solve, round_dual
from joint_five_polish import polish


def lean_proposal(args):
    """Use a subset of Gram blocks for the numerical proposal only."""
    from index_joint import trace
    import joint_triples
    import joint_triples_cycles

    skip = {
        f"joint_{name}.py"
        for name in (
            "neighbor_frame",
            "neighbor_root",
            "neighbor_projection",
            "neighbor_center",
            "harmonic",
            "neighbors",
            "quotient",
            "terminal",
            "terminal_projection",
        )
    }
    with trace():
        t = joint_five.model(args.case, counts(args), args.edges, unit=False)
    joint_triples_cycles.apply(t)
    joint_triples.apply(t)
    if args.paths:
        joint_five.paths(t)
    if args.frames:
        joint_five.frames(t)
    if args.conditional:
        joint_five.conditional(t, args.case, counts(args), args.edges)
    keep = np.array([key[0] not in skip for key in t.blocks.origins])
    sizes = np.array([len(b) for b in t.blocks])
    take = np.repeat(keep, sizes * (sizes + 1) // 2)
    t.blocks = [b for b, k in zip(t.blocks, keep) if k]
    dual = solve(t, {}, eps=0, shift=True, threads=args.threads)
    full = np.zeros(len(take))
    full[take] = dual["yb"]
    dual["yb"] = full
    return dual


def arrange(dual, s, base, extra_start, args):
    """Restore the row order used in verification and pad missing rows by zero."""
    p = dual["yp"]
    if len(p) > base and not (args.cycles and args.triples):
        raise ValueError("a lean proposal requires --cycles --triples")
    y = np.zeros(len(s.pos))
    y[:base] = p[:base]
    y[extra_start : extra_start + len(p) - base] = p[base:]
    dual["yp"] = y
    for key, n in (("ye", len(s.eq)), ("yb", sum(len(b) * (len(b) + 1) // 2 for b in s.blocks))):
        dual[key] = np.pad(dual[key], (0, n - len(dual[key])))


def main():
    p = parse()
    p.description = __doc__
    p.add_argument(
        "--lean", action="store_true", help="omit selected Gram blocks in the SDP proposal"
    )
    p.add_argument("--diagonal", action="store_true", help="omit two-column cuts")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--load", type=Path, help="Reuse a numerical proposal")
    p.add_argument("--save", type=Path, help="Save a numerical proposal before polishing")
    p.add_argument("--out", type=Path, help="Write an integer certificate after exact verification")
    args = p.parse_args()
    s = joint_five.model(args.case, counts(args), args.edges, unit=False)
    if args.lean and not (args.cycles and args.triples):
        p.error("--lean requires --cycles and --triples")
    if args.load:
        with np.load(args.load, allow_pickle=False) as data:
            dual = dict(data)
    elif args.lean:
        dual = lean_proposal(args)
    else:
        dual = solve(s, {}, eps=0, shift=True, threads=args.threads)
    if args.save:
        with args.save.open("xb") as f:
            np.savez(f, **dual)
    base = len(s.pos)
    joint_five.unit_rows(s, cross=True)
    extra_start = finish(s, args)
    if hasattr(s, "unit_cols"):
        del s.unit_cols
    arrange(dual, s, base, extra_start, args)
    polish(s, dual, intervals=args.intervals, pairs=not args.diagonal)
    cert = round_dual(s, dual, 10**14, target=False)
    check(s, cert, args)
    if args.out:
        with args.out.open("xb") as f:
            f.write(gzip.compress(json.dumps(cert, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    main()
