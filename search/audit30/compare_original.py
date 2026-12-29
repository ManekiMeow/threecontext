"""Optional differential tests. This script alone imports the original checkers."""

import os
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace
from fractions import Fraction

from pair_types import STRICT, diagrams, orbit, admitted
from pins import OPUS, git, unpack


def compare(filt, verify, elem):
    # Feed the independent records, including names and orbits, to the original
    # filters. The connection to the actual encoder is checked in replay.py.
    records = diagrams()
    ids = {key: i for i, key in enumerate(sorted(set(map(orbit, records))), 1)}
    pairs = {}
    for key, (d, h, _) in records.items():
        assert elem.Elem.possible(None, *key, d, h)
        pairs[key] = SimpleNamespace(r={ids[orbit(key)]: 1}, degree=lambda n, pair=(d, h): pair[n])
    s = SimpleNamespace(pairs=pairs)
    for skip in [STRICT, {3, 7}, {4, 5, 6}, set(range(3, 8)), set()]:
        sizes = STRICT - skip
        actual = {k for k, (d, h, _) in records.items() if filt.ok(k, d, h, sizes)}
        assert actual == admitted(sizes)
    for case in ["leaf", "noleaf"]:
        result = verify.keep(s, case)
        assert result == {ids[orbit(k)] for k in admitted(leaf=case == "leaf")}
        print("Original keep agrees", case, len(result))


def main():
    if not __debug__:
        raise RuntimeError("Run normally. Only the negative control needs optimization.")
    with unpack() as root:
        p = Path(root) / "search"
        e = p / "minimality_work/round10/elementary"
        os.environ["DEGREE30"] = str(p / "degree30")
        for f in ["checkE.py", "verify.py", "filt.py"]:
            (e / f).write_bytes(
                git("show", OPUS + ":search/minimality_work/round10/elementary/" + f)
            )
        sys.path.insert(0, str(e))
        import filt, verify, elem

        compare(filt, verify, elem)
        # A one-dimensional, feasible toy. The multiplier -1 is illegal.
        sample = """
from types import SimpleNamespace
import checkE,elem
s=SimpleNamespace(one={0:1},ids={('moment',(),(),()):0},pairs={},eq=elem.T(),
                  pos=elem.T([{0:1}],[('toy.py:toy:1',)]),blocks=elem.T())
cert=dict(equalities={},nonnegative={'0':-1},factors={})
try:
    c,e,z=checkE.check(s,cert,set())
except AssertionError:
    print('rejected')
else:
    print(c,e,c+e<0)
"""
        for opt, expect in [([], "rejected"), (["-O"], "-17592186044416 0 True")]:
            result = subprocess.check_output(
                [sys.executable, *opt, "-B", "-S", "-c", sample], cwd=e, text=True
            )
            print("Original negative-weight test", opt, result.strip())
            assert result.strip() == expect
        # A leaf bound of 1/4 would fail even on the included half-grid point.
        x, y, z = Fraction(1, 18), Fraction(8, 9), Fraction(1, 18)
        bound = 10 / (1 / x + 1 / y + 1 / z)
        assert bound == Fraction(*elem.cap((1, 9))) == Fraction(80, 297) > Fraction(1, 4)
        print("Leaf (1,9), 10p bound", bound)
        # Mutate only cap and the loop bounds, preserving the printed decision.
        import inspect

        src = inspect.getsource(elem.check_caps)
        assert "or a==1" in src
        src = src.replace("range(1,10)", "[1]").replace("range(a,11-a)", "[9]")
        src = src.replace("range(0,201)", "[0,100]")
        decisions = []
        space = dict(F=Fraction, cap=lambda d: (1, 4), print=lambda *args: decisions.append(args))
        exec(src, space)
        space["check_caps"]()
        assert len(decisions) == 1 and decisions[0][-1] and decisions[0][-2] > 0.25
        print("Original cap check with deliberately false leaf cap", *decisions[0])


if __name__ == "__main__":
    main()
