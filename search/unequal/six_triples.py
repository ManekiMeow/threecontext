"""Additional direct tests and remaining partitions. See SIX_TRIPLES.md."""

import argparse
import gzip
import json
from pathlib import Path

import six_roles as roles
from six_from_eleven import verify
from six_incomparable import remaining as before

FILE = Path(__file__).with_suffix(".json.gz")
# Zero-based positions in the full population list for each mask triple.
DIRECT = {
    (1, 2, 12): {7, 8},
    (1, 6, 10): {3, 8, 12, 13},
    (1, 6, 24): {11},
    (3, 5, 6): {0, 1, 3, 4, 5, 8, 9, 10, 12, 13, 15},
    (3, 5, 10): {9, 11, 16, 17, 18, 22},
    (3, 5, 24): {24},
}


def cases():
    for seq, indices in DIRECT.items():
        for i, (co, op) in enumerate(roles.populations(seq)):
            if i in indices:
                yield seq, co, op


def remaining():
    removed = {roles.key(s, c) for s, c, _ in cases()}
    for seq, co, op in before():
        if roles.key(seq, co) not in removed:
            yield seq, co, op


def key(seq, co, op):
    return roles.key(seq, co)


build = roles.model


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
    assert len(certs) == 25 and set(certs) == {key(*c) for c in cases()}
    if args.generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
