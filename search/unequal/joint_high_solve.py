"""Generate or reuse a numerical proposal for joint_high.py. See JOINT_HIGH.md."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np

import joint_high
from joint_five_check import verify
from joint_five_quick import quick_polish
from joint_solve import solve, round_dual


def finish(s, dual):
    """Give the verification-only rows initial multiplier zero before fitting."""
    size = len(s.pos)
    if dual["yp"].shape != (size,):
        raise ValueError("proposal does not match the base model")
    joint_high.finish(s)
    dual["yp"] = np.pad(dual["yp"], (0, len(s.pos) - size))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--save", type=Path, help="save a fresh solve here before fitting")
    source.add_argument("--load", type=Path, help="reuse the given proposal")
    p.add_argument("--six", action="store_true", help="use the stronger degree-six system")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--sdp-seconds", type=float)
    p.add_argument("--out", type=Path, required=True, help="write only on exact success")
    args = p.parse_args()
    if not __debug__:
        p.error("run with assertions enabled")
    if args.out.exists() or (args.save and args.save.exists()):
        p.error("use fresh output names")
    if args.sdp_seconds is not None and (args.load or not np.isfinite(args.sdp_seconds)
                                        or args.sdp_seconds <= 0):
        p.error("only set a finite positive limit for a new solve")

    if args.six:
        import joint_six

        s = joint_six.base()
    else:
        s = joint_high.base()
    if args.load:
        with np.load(args.load, allow_pickle=False) as data:
            dual = dict(data)
    else:
        dual = solve(s, {}, eps=0, shift=True, threads=args.threads, seconds=args.sdp_seconds)
        with args.save.open("xb") as file:
            np.savez(file, **dual)
    finish(s, dual)
    quick_polish(s, dual, intervals=True)
    cert = round_dual(s, dual, 10**14, target=False)
    verify(s, cert)
    with args.out.open("xb") as file:
        file.write(gzip.compress(json.dumps(cert, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    main()
