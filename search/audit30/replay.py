"""Standalone exact replay. Run python -S search/audit30/replay.py."""

import argparse
from arithmetic import selftest, verify
from pair_types import compare, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", nargs="?", choices=["leaf", "noleaf", "both"], default="both")
    parser.add_argument(
        "--rebuild",
        action="store_true",
        help="also compare independent coefficient reconstructions",
    )
    opts = parser.parse_args()
    selftest()
    counts()
    from audit_model import ELEM, build

    s = build("leaf" if opts.case == "both" else opts.case)
    compare(s)
    if opts.rebuild:
        from base.rebuild import run
        from high.check_high import check
        from middle import compare_rows
        from coverage_check import coverage

        coverage(s, opts.case != "noleaf")

        r = run(s)
        compare_rows(s, r)
        del r
        check(s)
    for case in ["leaf", "noleaf"] if opts.case == "both" else [opts.case]:
        if case == "noleaf" and opts.case == "both":
            # The leaf model differs by exactly this final inequality.
            assert s.origins["pos"].pop() == ("elem.py", 110)
            s.pos.pop()
        print(case, len(s.ids), len(s.eq), len(s.pos), len(s.blocks), flush=True)
        verify(s, ELEM / ("cert_" + case + ".json.gz"), case)


if __name__ == "__main__":
    main()
