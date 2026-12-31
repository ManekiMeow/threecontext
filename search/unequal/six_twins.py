"""Restrict a triple at a six into the eleven. See SIX_TWINS.md."""

import argparse
import gzip
import json
from pathlib import Path

from six_from_eleven import Cover, verify
from six_roles import PROVED, groups, layout, model, opposite_six, populations
from unequal import total

FILE = Path(__file__).with_suffix(".json.gz")
SPLIT = ((1, 6, 24), {7: 3, 4: 2, 2: 2, 1: 1, 0: 2})
HEAVY = ((3, 5, 24), {7: 3, 4: 2, 2: 1, 1: 1, 0: 3})
SINGLE = ((1, 2), (1, 3), (2, 1), (2, 2), (3, 3))
BOTH = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2))


def degrees(seq, co):
    return [
        (sum(n for s, n in co.items() if s >> i & 1), 5 - m.bit_count())
        for i, m in enumerate(seq)
    ]


def selected(seq, co):
    return co[7] == 3 or max(map(sum, degrees(seq, co))) >= 9


def remaining():
    for seq in groups(3):
        if seq in PROVED:
            continue
        for co, op in populations(seq):
            if opposite_six(co) or selected(seq, co):
                continue
            yield seq, co, op


def make(seq, co, options, k, h):
    n, c, rel, autos = layout(seq, co, options)
    T, A, B = c
    a = A[1]
    R, W = T[-1], B[-1]
    assert n[a] == 2
    new = []
    sizes = []
    for i in range(len(n)):
        if i == R:
            new += [(i, 0), (i, 1)]
            sizes += [k, 7 - k]
        elif i == a:
            new += [(i, 0), (i, 1)]
            sizes += [1, 1]
        elif i == W:
            new += [(i, 0), (i, 1)]
            sizes += [h, 6 - h]
        else:
            new += [(i, 0)]
            sizes.append(n[i])
    cls = [[j for j, (i, t) in enumerate(new) if i in C] for C in c]

    def contact(y, z):
        (i, r), (j, s) = sorted((new[y], new[z]))
        if i == R and j == a and s == 0:
            return int(r == 0)
        if i == a and r == 0 and j == W:
            return int(s == 1)
        if i == R and r == 0 and j == W and s == 1:
            return 0
        if i == R and r == 0 and j == W and s == 0 and min(k, h) == 1:
            return 1
        return rel(i, j)

    sym = [[new.index((g[i], j)) for i, j in new] for g in autos]
    z = Cover(sizes, cls, contact, sym)
    z.build()
    return z


def masses(z):
    T, A, _ = z.C
    z.pos.append(
        total(z.p(i) for i in T[:3])
        - total(z.p(i) for i in A[: 1 + (1 if z.n[A[1]] == 2 else 2)])
    )
    for a in A[1:]:
        if not all(z.adj(i, a) == 1 for i in T[:3]):
            continue
        n = z.n[a]
        z.pos.append(8 * n * z.one - 45 * (n * z.p(A[0]) + z.p(a)))
    z.dedup()


def twin(seq, co, options, k, h):
    n, c, rel, autos = layout(seq, co, options)
    T, A, B = c
    a = A[1]
    R, W = T[-1], B[-1]
    new = []
    sizes = []
    for i in range(len(n)):
        if i == R:
            row = [3 + k, 2 - k, 2 - k, k]
        elif i == a:
            row = [0, 1, 1, 0]
        elif i == W:
            row = [h, 3 - h, 3 - h, h]
        else:
            row = [n[i]]
        for j, t in enumerate(row):
            if t:
                new.append((i, j))
                sizes.append(t)
    cls = [[j for j, (i, t) in enumerate(new) if i in C] for C in c]

    def contact(y, z):
        (i, r), (j, s) = sorted((new[y], new[z]))
        if i == R and j == a:
            return int(bool(r & s))
        if i == a and j == W:
            return int(not r & s)
        if i == R and j == W and r:
            if r & ~s:
                return 0
            if r == 3 and h == 1:
                return 1
        return rel(i, j)

    sym = []
    for g in autos:
        for t in (0, 1):
            sym.append(
                [new.index((g[i], (3 - j if t and j in [1, 2] else j))) for i, j in new]
            )
    z = Cover(sizes, cls, contact, sym)
    z.build()
    return z


def cases():
    for j, seq in enumerate(groups(3)):
        for i, (co, op) in enumerate(populations(seq)):
            if seq in PROVED or opposite_six(co) or not selected(seq, co):
                continue
            if (seq, co) == SPLIT:
                for k, h in SINGLE:
                    z = make(seq, co, op, k, h)
                    masses(z)
                    yield f"single{k}{h}", z
                for k, h in BOTH:
                    z = twin(seq, co, op, k, h)
                    masses(z)
                    yield f"twin{k}{h}", z
            else:
                z = model(seq, co, op)
                if (seq, co) == HEAVY:
                    masses(z)
                yield f"row{j}_{i:02}", z


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run with assertions")
    certs = {} if args.generate else json.loads(gzip.decompress(FILE.read_bytes()))
    seen = set()
    for name, z in cases():
        print(name, flush=True)
        if args.generate:
            import joint_solve as js

            dual = js.solve(
                z, {}, eps=1e-8, shift=True, reg=1e-6, chordal=name != "single13"
            )
            js.polish(z, {}, dual)
            certs[name] = js.round_dual(z, dual, 10**11, target=False)
        verify(z, certs[name])
        seen.add(name)
    assert set(certs) == seen and len(seen) == 28
    rows = list(remaining())
    assert len(rows) == 134
    assert max(sum(a + b for a, b in degrees(seq, co)) for seq, co, _ in rows) == 23
    if args.generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
