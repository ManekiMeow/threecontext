"""Three positions meeting E at a six from the eleven. See SIX_MATCHING.md."""

import argparse
import gzip
import json
from itertools import permutations, product
from pathlib import Path

from six_companion_star import system as star
from six_from_eleven import Cover, verify

FILE = Path(__file__).with_suffix(".json.gz")


def cases():
    for k, h in [(1, 2), (1, 3), (2, 3)]:
        for j in (0, 1):
            yield "116", k, h, j
        yield "hall", k, h, 0


def key(mode, k, h, j):
    if mode == "hall":
        return f"hall{k}{h}{j}"
    return f"emat{mode}_{k}{h}{j}"


def entry(mode, r, b):
    if mode in ("hall", "pair"):
        if r == b:
            return 1
        if mode == "pair" and min(r, b) > 0:
            return 0
        return None
    return (int(mode[b]) >> r) & 1


def build(mode, k, h, j):
    base = star(k, h, j, 0)
    _, A, B = base.C
    E = A[-1]
    # Split the last group of A into three labelled events.
    new = [(i, r) for i in base.V for r in range(3 if i == E else 1)]
    cls = [[i for i, (l, r) in enumerate(new) if l in g] for g in base.C]
    n = [1 if i == E else base.n[i] for i, r in new]

    def rel(v, w):
        (i, r), (t, _) = sorted((new[v], new[w]))
        if i == E and t in B[:3]:
            return entry(mode, r, t - B[0])
        return base.adj(i, t)

    sym = []
    for g in base.autos:
        for p in permutations(range(3)):
            if any(
                entry(mode, p[r], g[B[b]] - B[0]) != entry(mode, r, b)
                for r, b in product(range(3), repeat=2)
            ):
                continue
            u = [new.index((g[i], p[m] if i == E else 0)) for i, m in new]
            assert all(rel(a, b) == rel(u[a], u[b]) for a in u for b in u)
            sym.append(u)
    y = Cover(n, cls, rel, sym)
    y.build()
    return y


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

            dual = js.solve(
                z, {}, eps=1e-8, shift=True, reg=1e-6, chordal=name != "hall120"
            )
            js.polish(z, {}, dual)
            certs[name] = js.round_dual(z, dual, 10**11, target=False)
        verify(z, certs[name])
    assert len(certs) == 9 and set(certs) == {key(*c) for c in cases()}
    if args.generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
