"""Generate or reuse a numerical proposal for joint_high.py. See JOINT_HIGH.md."""

import argparse
import gzip
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import joint_high
from joint_five_check import verify
from joint_five_quick import quick_polish
from joint_intervals import Bounds
from joint_solve import round_dual, solve


def finish(s, dual):
    """Give the verification-only rows initial multiplier zero before fitting."""
    size = len(s.pos)
    if dual["yp"].shape != (size,):
        raise ValueError("proposal does not match the base model")
    joint_high.finish(s)
    dual["yp"] = np.pad(dual["yp"], (0, len(s.pos) - size))


def reduced_proposal(s, m, sec, threads):
    """Drop forced coordinates for the numerical proposal and pad back every index.

    The verifier still uses the original forms, matrices and intervals.
    Only rows before m are passed to the solver.
    """
    bounds = Bounds(s)
    bounds.refine(4)
    skip = set(bounds.zeros())
    keep = [i for i in range(len(s.ids)) if i not in skip]
    reindex = {i: k for k, i in enumerate(keep)}

    def f(row):
        return {reindex[i]: v for i, v in row.items() if v and i not in skip}

    t = SimpleNamespace(ids=keep, eq=[f(r) for r in s.eq], pos=[], blocks=[])
    rows = []
    for i, r in enumerate(s.pos[:m]):
        z = f(r)
        if z:
            t.pos.append(z)
            rows.append(i)
    terms = []
    offset = 0
    for b in s.blocks:
        take = [i for i, line in enumerate(b) if f(line[i])]
        if take:
            t.blocks.append([[f(b[i][h]) for h in take] for i in take])
            terms.extend(
                offset + i * (i + 1) // 2 + h for i in take for h in take if h <= i
            )
        offset += len(b) * (len(b) + 1) // 2
    print("Omit", len(skip), m - len(rows), offset - len(terms), flush=True)
    dual = solve(t, {}, eps=0, shift=True, threads=threads, seconds=sec, reg=1e-7)
    for k, index, size in (
        ("x", keep, len(s.ids)),
        ("yp", rows, len(s.pos)),
        ("yb", terms, offset),
    ):
        new = np.zeros(size)
        new[index] = dual[k]
        dual[k] = new
    return dual


def main():
    p = argparse.ArgumentParser(description=__doc__)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "--save", type=Path, help="save a fresh solve here before fitting"
    )
    source.add_argument("--load", type=Path, help="reuse the given proposal")
    mode = p.add_mutually_exclusive_group()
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
        "--low", action="store_true", help="maximum four allowing degree two"
    )
    mode.add_argument(
        "--witness",
        action="store_true",
        help="alternative six model with interval reduction",
    )
    mode.add_argument(
        "--six", action="store_true", help="use the stronger degree-six system"
    )
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--sdp-seconds", type=float)
    p.add_argument(
        "--out", type=Path, required=True, help="write only on exact success"
    )
    args = p.parse_args()
    if not __debug__:
        p.error("run with assertions enabled")
    if args.out.exists() or (args.save and args.save.exists()):
        p.error("use fresh output names")
    if args.sdp_seconds is not None and (
        args.load or not np.isfinite(args.sdp_seconds) or args.sdp_seconds <= 0
    ):
        p.error("only set a finite positive limit for a new solve")

    reduced = (
        args.witness
        or args.lists
        or args.sectors
        or args.only_eleven
        or args.matched
        or args.frames
        or args.two_x
        or args.balanced
        or args.hub
    )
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
    elif args.six or args.witness:
        import joint_six

        s = joint_six.base(witness=args.witness)
    else:
        s = joint_high.base()
    if reduced:
        m = len(s.pos)
        joint_high.finish(s)
    if args.load:
        with np.load(args.load, allow_pickle=False) as data:
            dual = dict(data)
    else:
        if reduced:
            dual = reduced_proposal(s, m, args.sdp_seconds, args.threads)
        else:
            dual = solve(
                s, {}, eps=0, shift=True, threads=args.threads, seconds=args.sdp_seconds
            )
        with args.save.open("xb") as file:
            np.savez(file, **dual)
    if not reduced:
        finish(s, dual)
    quick_polish(s, dual, intervals=True)
    cert = round_dual(s, dual, 10**14, target=False)
    verify(s, cert)
    with args.out.open("xb") as file:
        file.write(
            gzip.compress(json.dumps(cert, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
