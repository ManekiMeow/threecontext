"""Build the full degree model or explore its numerical relaxation.

With no optimizer requested the only dependency is the standard library.
The optional numerical run can be expensive. A near-zero common shift
does not determine feasibility in either direction.
"""

import argparse
import gzip
import json
from fractions import Fraction
from pathlib import Path

from model import System, total
from verify import verify
from whole import problem


def report(s, x):
    """Diagnostics from an approximate iterate."""

    def value(f):
        return sum(c * x[i] for i, c in f.items())

    low = total(p.r for p in s.rows(0) if min(p.degree()) <= 2)
    print("Approximate iterate, low events", 30 * value(low))
    low_types = {}
    for pair in s.rows(0):
        d = tuple(sorted(pair.degree()))
        if d[0] <= 2:
            low_types[d] = low_types.get(d, 0) + 30 * value(pair.r)
    print("Fractional low populations by unordered degree", sorted(low_types.items()))
    if ("four", "frame", "u", 0, 7) in s.ids:
        def moment(a, j):
            return 18 * 2**j * x[s.ids["four", "frame", "u", a, j]]

        for a, label in [(0, "positive"), (1, "negative magnitudes")]:
            sixth, seventh = moment(a, 6), moment(a, 7)
            print(label, "sixth, seventh, difference", sixth, seventh, seventh - sixth)
        print("At least one seventh minus sixth must be nonpositive in a single realization.")
        if ("four", "frame", "u", 2, 1) in s.ids:
            print("Total marked weight e", 54 * x[s.ids["four", "frame", "u", 2, 1]])
    if ("four", "sum", "Q") in s.ids:
        D, C, Q = [32 * x[s.ids["four", "sum", name]] for name in "DCQ"]
        print("D, C, Q", D, C, Q)
        print("L, O", D - C + Q / 2 - 3 / 8, Q / 2 + 3 / 8 - D - C)


def check(s, cert, args):
    if args.involution:
        from verify_rank_two import verify as check_rank_two

        check_rank_two(s, cert)
    else:
        verify(s, cert)


def explore(s, args):
    import numpy as np
    from generate import round_dual, scale, solve
    from generate_projections import select_equations

    relaxed = System()
    relaxed.ids = dict(s.ids)
    u = relaxed.var("eps")
    keep = select_equations(s.eq)
    relaxed.eq = [s.eq[i] for i in keep]
    relaxed.pos = [row + scale(row) * u for row in s.pos]
    relaxed.blocks = [
        [[x + u if i == j else x for j, x in enumerate(row)] for i, row in enumerate(block)]
        for block in s.blocks
    ]
    divisors = []
    if args.normalize:
        for index, block in enumerate(relaxed.blocks):
            weight = max(scale(row) for line in block for row in line)
            divisor = max(1, int((weight / 32) ** 0.5))
            divisors.append(divisor)
            if divisor > 1:
                relaxed.blocks[index] = [
                    [{k: v / divisor**2 for k, v in cell.items()} for cell in line]
                    for line in block
                ]
    objective = np.zeros(len(relaxed.ids))
    objective[-1] = args.penalty
    options = {
        "verbose": True,
        "direct_solve_method": "faer",
        "static_regularization_constant": args.regularization,
        "dynamic_regularization_delta": 2e-7,
        "iterative_refinement_stop_ratio": 1.1,
        "iterative_refinement_max_iter": 25,
        "tol_gap_abs": 1e-11,
        "tol_feas": 1e-11,
        "max_step_fraction": 0.96,
        "max_iter": args.iterations,
    }
    ans = solve(relaxed, objective, options=options)
    print("Shift, solver status, residuals", ans.x[-1], ans.status, ans.r_prim, ans.r_dual)
    if args.iterate:
        np.savez(args.iterate, x=ans.x, z=ans.z, keep=keep)
    report(s, ans.x)
    if not ans.z[0] < 0:
        print("No candidate separator")
        return
    cert = round_dual(relaxed, ans, denominator=10**14)
    # Return to the original integer Gram convention before exact verification.
    for divisor, rows in zip(divisors, cert["factors"]):
        for row in rows:
            row[:] = [round(v / divisor) for v in row]
    multipliers = [0] * len(s.eq)
    for i, y in zip(keep, cert["equalities"], strict=True):
        multipliers[i] = y
    cert["equalities"] = multipliers
    try:
        check(s, cert, args)
    except ValueError as exc:
        if str(exc) != "no strict separation":
            raise
        print("No strict separation by integer replay")
        return
    if args.certificate:
        args.certificate.write_bytes(
            gzip.compress(json.dumps(cert, separators=(",", ":")).encode(), mtime=0)
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paired", action="store_true", help="separate two-contact middle events")
    parser.add_argument(
        "--classes", action="store_true", help="add the optional two large class Gram matrices"
    )
    parser.add_argument(
        "--walks", action="store_true", help="add path, class count and spectral constraints"
    )
    parser.add_argument(
        "--products",
        action="store_true",
        help="add --walks and condition projection products on degrees and edges",
    )
    parser.add_argument(
        "--spectra", action="store_true", help="add --products, frame and principal angle measures"
    )
    parser.add_argument(
        "--joint",
        action="store_true",
        help="add --spectra with incidence sums and signed frame columns",
    )
    parser.add_argument(
        "--normalize", action="store_true", help="rescale large Gram blocks for the numerical solve"
    )
    parser.add_argument(
        "--negative-window", type=Fraction, nargs=2, metavar=("LEFT", "RIGHT"),
        help="imply --spectra and restrict the largest unmarked negative magnitude of S",
    )
    parser.add_argument(
        "--q-window", type=Fraction, nargs=2, metavar=("LEFT", "RIGHT"),
        help="imply --spectra and restrict Q in dimension 19",
    )
    layers = parser.add_mutually_exclusive_group()
    layers.add_argument(
        "--no-angles", action="store_true", help="omit the unweighted angle and frame tests"
    )
    layers.add_argument(
        "--dimension19", action="store_true", help="also impose the dimension-19 bounds"
    )
    layers.add_argument(
        "--involution", action="store_true", help="use the S^3=S system of note 127"
    )
    choices = parser.add_mutually_exclusive_group()
    choices.add_argument("--solve", action="store_true")
    choices.add_argument("--verify", type=Path, help="read a gzipped integer certificate")
    parser.add_argument("--iterate", type=Path, help="save numerical arrays with --solve")
    parser.add_argument("--certificate", type=Path, help="save only if integer verification passes")
    parser.add_argument("--penalty", type=float, default=5)
    parser.add_argument("--regularization", type=float, default=1e-8)
    parser.add_argument("--iterations", type=int, default=120)
    args = parser.parse_args()
    if args.q_window is not None:
        a, b = args.q_window
        if not args.dimension19 or args.negative_window is not None:
            parser.error("--q-window requires --dimension19 and excludes --negative-window")
        if not Fraction(199, 10) <= a <= b <= Fraction(81, 4):
            parser.error("Expected 19.9 <= LEFT <= RIGHT <= 20.25")
        args.spectra = True
    if args.negative_window is not None:
        a, b = args.negative_window
        if not 0 <= a <= b <= Fraction(3, 2):
            parser.error("Expected 0 <= LEFT <= RIGHT <= 3/2")
        args.spectra = True
    if args.penalty <= 0 or args.regularization <= 0 or args.iterations < 1:
        parser.error("Expected positive solver parameters")
    if (args.walks or args.products or args.spectra or args.joint) and args.no_angles:
        parser.error("The path and product tests need the angle layer")
    if args.involution and (args.paired or args.joint or args.spectra or args.classes):
        parser.error("--involution uses the fixed model and residual bounds of note 127")
    s = problem(
        paired=args.paired,
        dimension19=args.dimension19,
        angles=not args.no_angles,
        classes=args.classes,
        walks=args.walks,
        products=args.products,
        spectra=args.spectra,
        joint=args.joint,
        involution=args.involution,
        negative_window=args.negative_window,
        q_window=args.q_window,
    )
    print(
        "Variables, PSD blocks, equations, scalar inequalities",
        len(s.ids),
        len(s.blocks),
        len(s.eq),
        len(s.pos),
        flush=True,
    )
    if args.solve:
        explore(s, args)
    elif args.verify:
        check(s, json.loads(gzip.decompress(args.verify.read_bytes())), args)


if __name__ == "__main__":
    main()
