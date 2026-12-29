"""At most eleven low directions from the eleven. See ELEVEN_DIRECTIONS.md."""

import argparse
import gzip
import json
from pathlib import Path

from low_cost import system, verify

FILE = Path(__file__).with_suffix(".json.gz")


def tests():
    for kind in ("S", "D", "SD", "DD"):
        masks = (3, 5)[: len(kind)]
        o = system(masks, (1 << (len(kind) + 1)) - 1, 4225 * len(kind))
        score = o.pos.pop()
        for role, mask in zip(kind, masks, strict=True):
            t = 9 * o.var("mass", ("R", mask))
            if role == "S":
                o.pos.append(1000 * t - 812 * o.one)
                score = score + 20000 * t - 16800 * o.one
            else:
                o.pos.append(648 * o.one - 1000 * t)
        o.pos.append(score)
        yield kind, o


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    create = parser.parse_args().generate
    data = {} if create else json.loads(gzip.decompress(FILE.read_bytes()))
    for kind, o in tests():
        print(kind, len(o.blocks[0]))
        if create:
            from generate import round_dual, solve

            data[kind] = round_dual(o, solve(o))
        verify(o, data[kind])
    print("Four integer inequalities verified")
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    main()
