"""Small rational infeasibility certificates for pair profiles at uniform weights."""

import gzip
import json
from pathlib import Path
from collections import Counter

from profiles import CASES, catalog, sym
from unequal import Bank, View
from verify import residual

SHAPE = (10, 10, 11)
FILES = {
    shape: Path(__file__).with_name(name + ".json.gz")
    for shape, name in zip(CASES[1:], ("uniform31", "uniform32a", "uniform32b"), strict=True)
}


def orbit(entry):
    return min(k for k, _, _ in sym(*entry))


def make(entry):
    o, dest, edge, n = entry
    s = Bank(o)
    v = View(s, o)
    p = v.pair_block((0, dest), ((0, 1),) if edge else (), n)
    v.limit(p, True)
    s.eq.append(p.r - s.one)
    return s


def verdict(s, cert):
    c, r = residual(s, cert)
    return c + 10 * sum(map(abs, r.values())) < 0


def generate(shape=SHAPE):
    from generate import solve, round_dual

    bad = []
    for entry in sorted({orbit(e) for e in catalog(shape, 1, 12, True, True)}):
        s = make(entry)
        result = solve(s)
        if result.z[0] < -1e-8:
            cert = round_dual(s, result)
            if verdict(s, cert):
                bad.append((entry, cert))
    return bad


def check(shape=SHAPE):
    print(shape)
    records = catalog(shape, 1, 12, True, True)
    cases = {orbit(e) for e in records}
    bad = set()
    with gzip.open(FILES[shape]) as f:
        for (o, dest, edge, n), cert in json.load(f):
            entry = tuple(o), dest, edge, tuple(map(tuple, n))
            if entry not in cases or entry in bad or not verdict(make(entry), cert):
                raise ValueError(entry)
            bad.add(entry)

    def tab(entries):
        return Counter((e[0][0], e[1], e[2]) for e in entries)

    print("by root size, destination, edge:", tab(cases), tab(bad))
    print("profiles", len(cases), "excluded", len(bad), "remaining", len(cases - bad))
    large = set()
    threes = set()
    for (a, b, c), dest, _, n in cases - bad:
        if dest or a != 10:
            continue
        d, e = sorted(tuple(t[j] + t[2] for t in n[1:]) for j in (0, 1))
        m, l = n[1][2], n[2][2]
        if m >= 2 and l >= 2:
            large.add((d, e, m, l))
        if d == e == (3, 3):
            threes.add((m, l))
    print("both common counts at least two", sorted(large))
    print("both roots type (3,3)", sorted(threes))
    return {e for e in records if orbit(e) not in bad}


if __name__ == "__main__":
    for shape in FILES:
        check(shape)
