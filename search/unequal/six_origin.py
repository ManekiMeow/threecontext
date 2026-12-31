"""Eliminate a six from the eleven at minimum degree three. See SIX_ORIGIN.md."""

import argparse
import gzip
import json
from pathlib import Path

import six_matching
from seven_labels import add
from six_from_eleven import verify

FILE = Path(__file__).with_suffix(".json.gz")


def cases():
    yield "hall", 1, 2
    yield "hall", 2, 3
    yield "pair", 1, 3
    yield "356", 1, 3


def key(mode, k, h):
    if mode == "hall":
        return f"hlabel1{k}{h}"
    if mode == "pair":
        return "hallpair"
    return f"emat{mode}_{k}{h}1"


def build(mode, k, h):
    z = six_matching.build(mode, k, h, 1)
    if mode == "356":
        return z
    T, A, B = z.C
    limits = {A[1]: (k, k), B[3]: (1, 1)}
    limits.update({i: (2, 3) for i in A[2:5]})
    limits.update({i: (3, 5) for i in A[5:]})
    limits.update({i: (1, 3) for i in B[:3]})
    limits.update({i: (3, 5) for i in B[4:]})
    add(z, T[3:], limits)
    return z


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run with assertions")
    certs = {} if args.generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for case in cases():
        name = key(*case)
        z = build(*case)
        print(name, flush=True)
        if args.generate:
            import joint_solve as js

            dual = js.solve(z, {}, eps=1e-8, shift=True, reg=1e-6)
            js.polish(z, {}, dual)
            certs[name] = js.round_dual(z, dual, 10**11, target=False)
        verify(z, certs[name])
    assert len(certs) == 4 and set(certs) == {key(*c) for c in cases()}
    if args.generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
