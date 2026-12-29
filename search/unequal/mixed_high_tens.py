"""A common high-degree budget for each ten opposite a second ten."""

import gzip
import json
import sys
from pathlib import Path

from mixed_high import check
from pair_five import partition
from unequal import total

FILE = Path(__file__).with_suffix(".json.gz")

# In thousandths. Keys are degrees from a ten into another ten.
ROW = {8: 38, 7: 68, 6: 91}
PAIR = {(6, 6): 177, (7, 6): 151, (7, 7): 128}


def cases():
    for d, cap in ROW.items():
        s = partition((1, 9), (10 - d, d), (None, None))
        s.pos.append(1000 * s.var("p", 0) - cap * s.one)
        yield f"row-{d}", s
    for (d, e), cap in PAIR.items():
        for m in range(d + e - 10, 6):
            s = partition((1, 1, 8), (10 - d - e + m, d - m, e - m, m), (None,) * 4)
            s.pos.append(1000 * (s.var("p", 0) + s.var("p", 1)) - cap * s.one)
            yield f"pair-{d}-{e}-{m}", s


def generate():
    from generate import round_dual, solve

    certs = {}
    for name, s in cases():
        cert = round_dual(s, solve(s))
        check(s, cert)
        certs[name] = cert
    blob = json.dumps(certs, separators=(",", ":")).encode()
    FILE.write_bytes(gzip.compress(blob, mtime=0))


def verify():
    with gzip.open(FILE) as f:
        certs = json.load(f)
    count = len(certs)
    for name, s in cases():
        check(s, certs.pop(name))
    if certs:
        raise ValueError("extra certificates")
    print(count, "verified high-degree mass inequalities")


def apply(s):
    """Add the two-ten bounds in the averaged system."""
    for (a, b, c), v in s.views.items():
        if a != 10 or b != 10:
            continue

        def weight(p, c=c):
            d, e = p.degree()
            return max(0, d - 5, e + 5 - c)

        s.pos.append(4 * s.one - 10 * total(weight(p) * p.r for p in v.rows(0)))
        for p in v.rows(0):
            d = p.degree()[0]
            e = p.degree(1)[0]
            if d in ROW:
                s.pos.append(ROW[d] * p.r - 100 * p.g[1][1])
            q = PAIR.get((max(d, e), min(d, e)))
            if q is not None:
                s.pos.append(q * p.r - 100 * (p.g[1][1] + p.g[2][2]))


if __name__ == "__main__":
    if "--generate" in sys.argv:
        generate()
    verify()
