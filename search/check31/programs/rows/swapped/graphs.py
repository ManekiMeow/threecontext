"""Maximal triangle-free graphs on 10+10+11 events for each certificate case (annealing in maxgraph.cpp)."""
import json
import os
import subprocess
import sys

import numpy as np

from load import make  # sets the path
import joint_five
from config import Config, formal
from evalcoord import Values

HERE = os.path.dirname(os.path.abspath(__file__))
# ranges l01 h01 l02 h02 l10 h10 l12 h12 l20 h20 l21 h21 ; contexts 0,1 = tens, 2 = eleven
R4, R5 = (3, 4), (3, 5)
CASE = {
    "34": (R4, R4, R4, R4, R4, R4),
    "X": (R4, R4, R4, R4, R5, R5),
    "Y": (R4, R5, R4, R5, R4, R4),
    "Z": (R5, R4, R5, R4, R4, R4),
    "XY": (R4, R5, R4, R5, R5, R5),
    "XZ": (R5, R4, R5, R4, R5, R5),
    "YZ": (R5, R5, R5, R5, R4, R4),
    "XYZ": (R5, R5, R5, R5, R5, R5),
}


def graph(case, seed, steps=1500000, sizes=(10, 10, 11)):
    args = [str(x) for r in CASE[case] for x in r]
    out = subprocess.run([os.path.join(HERE, "maxgraph"), *map(str, sizes), str(seed), str(steps), *args], capture_output=True, text=True)
    if out.returncode:
        return None
    edges = [tuple(map(int, x.split())) for x in out.stdout.splitlines()]
    a, b, c = sizes
    return [list(range(a)), list(range(a, a + b)), list(range(a + b, a + b + c))], edges


if __name__ == "__main__":
    recs = {k: joint_five.records(k) for k in ("34", "X", "Y", "Z", "XY", "XZ", "YZ55", "XYZ55", "XYZ")}
    print({k: len(v) for k, v in recs.items()})
    store = {}
    for case in CASE:
        for seed in range(1, 1 + int(sys.argv[1])):
            g = graph(case, seed)
            if not g:
                print(case, seed, "none")
                continue
            V = Values(formal(*g, seed))
            r = V.records()
            print(case, seed, len(g[1]), "profiles", len(r), "outside", {k: len(r - v) for k, v in recs.items()})
            store[f"{case} {seed}"] = g[1]
    json.dump(store, open(os.path.join(HERE, "graphs.json"), "w"))
