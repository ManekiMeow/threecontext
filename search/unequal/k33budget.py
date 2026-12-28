"""Deficit bound for a complete three-by-three block in a pair of tens."""

import gzip
import json
from pathlib import Path

from three_by_four import check, propose
from three_by_three import HEAVY, heavy

FILE = Path(__file__).with_suffix(".json.gz")


def problem(code):
    size, eq, pos = heavy(tuple(map(int, code)))
    # f_X + f_Y consists of the three marks and the common column cell.
    v = [(12 if i in (1, 4, 7, size - 3) else -7 if i == 0 else 0) for i in range(size)]
    pos.append([x * (j == 0) + v[j] * (i == 0) for i, x in enumerate(v) for j in range(size)])
    return size, eq, pos


def run(generate=False):
    certs = {} if generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for code in sorted(HEAVY):
        args = problem(code)
        if generate:
            certs[code] = propose(*args)
        check(*args, certs[code])
    if generate:
        FILE.write_bytes(gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0))
    print("verified", len(HEAVY), "block budget tests")


if __name__ == "__main__":
    run()
