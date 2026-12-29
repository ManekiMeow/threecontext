"""Between two tens there are no opposite singletons."""

import gzip
import json
import sys
from itertools import combinations_with_replacement
from pathlib import Path

from mixed_low import check, coupled, propose

FILE = Path(__file__).with_suffix(".json.gz")


def run(generate=False):
    if generate:
        data = {}
    else:
        with gzip.open(FILE) as f:
            data = json.load(f)
    count = 0
    for hit in [0, 1]:
        for i, j in combinations_with_replacement([3, 4, 5], 2):
            s = coupled(hit, i, j, arbitrary=True)
            name = f"{hit}-{i}-{j}"
            if generate:
                cert = propose(s)
                if cert is None:
                    raise ValueError(name)
                data[name] = cert
            else:
                cert = data.pop(name)
            check(s, cert)
            count += 1
    if generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0)
        )
    elif data:
        raise ValueError("unexpected proof data")
    print(count, "verified opposite singleton tests")


if __name__ == "__main__":
    run("--generate" in sys.argv)
