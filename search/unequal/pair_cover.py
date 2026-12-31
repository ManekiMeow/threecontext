"""Any pair of mass at least 1/9 misses at least four events. See PAIR_COVER.md."""

import argparse
import gzip
import json
from pathlib import Path

from far_cover import system, verify

FILE = Path(__file__).with_suffix(".json.gz")
CASES = ((0, 3), (1, 2))


def key(a, b):
    return f"miss1{int(a > 0)}{a}{b}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run with assertions")
    certs = {} if args.generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for a, b in CASES:
        tag = key(a, b)
        z = system(a, b, shared=True)
        if args.generate:
            import joint_solve as js

            dual = js.solve(z, {}, eps=1e-8, shift=True, reg=1e-6)
            js.polish(z, {}, dual)
            certs[tag] = js.round_dual(z, dual, 10**11, target=False)
        verify(z, certs[tag])
    assert len(certs) == 2
    if args.generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
