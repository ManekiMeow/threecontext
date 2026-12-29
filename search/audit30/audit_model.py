"""Instrumented model for comparison. Import this before the pinned generator modules."""

import os
from pins import unpack
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CLEAN = unpack()
PINS = Path(CLEAN.name) / "search"
ROUND = PINS / "minimality_work" / "round10"
ELEM = ROUND / "elementary"
DEG = PINS / "degree30"
if not __debug__:
    raise RuntimeError("Run without -O. The pinned encoder has assertions.")
os.environ["DEGREE30"] = str(DEG)
sys.path[:0] = [str(ELEM), str(DEG), str(ROUND)]
import elem

if Path(elem.__file__) != ELEM / "elem.py" or Path(elem.model.__file__) != DEG / "model.py":
    raise RuntimeError("Unexpected module path")


def origin(tags):
    name, method, line = elem.line(tags).split(":")
    if name == "twice_split":
        name = "twice.py"
    return name, int(line)


def build(case):
    if case not in ("leaf", "noleaf"):
        raise ValueError(case)
    deg = [(i, j) for i in range(1, 10) for j in range(1, 11 - i) if i + j > 2]
    s = elem.problem(deg, False, "leaf" if case == "leaf" else "")
    s.origins = {}
    for key in ["eq", "pos", "blocks"]:
        table = getattr(s, key)
        assert len(table.tags) == len(table)
        s.origins[key] = [origin(t) for t in table.tags]
    return s


if __name__ == "__main__":
    from collections import Counter

    s = build(sys.argv[1])
    print("Variables", len(s.ids), "pairs", len(s.pairs))
    for k, t in s.origins.items():
        print(k, len(t), sorted(Counter(t).items()))
