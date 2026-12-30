"""Reconstruct the §5.7 multiplier examples from the saved census.

The census classification is separate from verifying an individual rank
certificate. Names e5u00_p131 etc. index the sorted canonical patterns
in the checked-in logs. No assumption of exact support is made.
"""

import ast
from functools import lru_cache
from itertools import combinations, permutations
import json
from pathlib import Path
import re

ROOT = Path(__file__).parent
LOGS = ROOT / "multiplier_runs"
PAIRS = tuple(combinations(range(4), 2))


def canonical(pattern, p, e):
    """Quotient by basis permutations and a common nonzero multiplier."""
    negate = (p - 1) // 2 % e
    candidates = []
    for perm in permutations(range(4)):
        sets = {}
        for (i, j), classes in zip(PAIRS, pattern):
            a, b = perm[i], perm[j]
            sets[min(a, b), max(a, b)] = [(x + (negate if b < a else 0)) % e for x in classes]
        for shift in range(e):
            candidates.append(tuple(tuple(sorted((x + shift) % e for x in sets[k])) for k in PAIRS))
    return min(candidates)


@lru_cache(None)
def census(e, kind):
    patterns = set()
    if kind in ("n", "t"):
        assert e == 6
        path = ROOT / "index6" / ("additional.txt" if kind == "n" else "templates.txt")
        graphs = {}
        for i, line in enumerate(path.read_text().splitlines()):
            index, p, g, *masks = map(int, line.split())
            assert index == 6 and len(masks) == 6 and all(0 < m < 64 for m in masks)
            pattern = tuple(tuple(a for a in range(e) if m >> a & 1) for m in masks)
            graphs[f"e6{kind}{i:02}_p{p}"] = (p, pattern)
        return graphs
    if kind == "s":
        for line in (LOGS / f"tmin_e{e}.log").read_text().splitlines():
            match = re.match(r"p=(\d+) pattern (.*?):", line)
            if match:
                p = int(match[1])
                pattern = [(x,) for x in ast.literal_eval(match[2])]
                patterns.add((p, canonical(pattern, p, e)))
    else:
        assert kind == "u"
        for path in LOGS.glob(f"union_theta_e{e}*.log"):
            for line in path.read_text().splitlines():
                match = re.match(r"p=(\d+) T=(.*) z=(.*): thetas .* PASS", line)
                if match:
                    p = int(match[1])
                    assert not any(ast.literal_eval(match[3]))
                    patterns.add((p, canonical(ast.literal_eval(match[2]), p, e)))
    return {
        f"e{e}{kind}{i:02}_p{p}": (p, pattern) for i, (p, pattern) in enumerate(sorted(patterns))
    }


def graph(name):
    match = re.fullmatch(r"e([56])([sunt])\d+_p\d+", name)
    if not match:
        return json.loads((ROOT / f"cayley4_candidate_{name}.json").read_text())
    e = int(match[1])
    p, pattern = census(e, match[2])[name]
    generator = next(g for g in range(2, p) if len({pow(g, j, p) for j in range(p - 1)}) == p - 1)
    sets = {
        f"{i}{j}": sorted(
            pow(generator, x + e * k, p) for x in classes for k in range((p - 1) // e)
        )
        for (i, j), classes in zip(PAIRS, pattern)
    }
    return dict(p=p, e=e, pattern=pattern, sets=sets)
