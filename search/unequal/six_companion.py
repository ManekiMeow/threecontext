"""Restrictions on the unique companion of a six in the eleven. See SIX_COMPANION.md."""

import argparse
import gzip
import json
from itertools import permutations
from pathlib import Path

from six_from_eleven import Cover, verify

FILE = Path(__file__).with_suffix(".json.gz")


def system(l, k, h, *, m=None, number=None, common=None):
    """D sizes l,2,2. Mark K (k), H (h), optionally K's mask or the Z partition."""
    refined = number is not None
    if refined:
        assert l == 1 and m is None and 0 <= common <= min(k, number)
        cells = {
            name: size
            for name, size in zip(
                ("both", "K", "Z", "rest"),
                [common, k - common, number - common, 7 - k - number + common],
                strict=True,
            )
            if size
        }
    else:
        cells = {"K": k, "rest": 7 - k}
    if m is not None:
        assert k == 1 and l == 2

    # T = y_i, cells. A = x,x',D_1,D_2,D_3,E (or E_1,F).
    # B = b_1,b_2,b_3,b_*,H,W-H.
    x = 3 + len(cells)
    b = x + 6 + refined
    n = (
        [1, 1, 1]
        + list(cells.values())
        + [1, 1, l, 2, 2]
        + ([2, 2] if refined else [5 - l])
        + [1, 1, 1, 1, h, 6 - h]
    )
    c = [range(x), range(x, b), range(b, b + 6)]
    ctx = {i: side for side, J in enumerate(c) for i in J}

    def relation(i, j):
        i, j = sorted((i, j))
        if ctx[i] == ctx[j]:
            return 0
        if i < 3:
            return int(j in (x, x + 1, x + 2 + i) or b <= j < b + 4 and j != b + i)
        if i < x:
            name = list(cells)[i - 3]
            K = name in ("K", "both")
            Z = name in ("Z", "both")
            if j in (x, x + 1):
                return int(j == x + 1 and K)
            if refined and j == b:
                return int(Z)
            if Z and j in (x + 2, x + 5, b + 3):
                return 0
            if K and j == b + 5:
                return 0
            if K and j == b + 4 and min(k, h) == 1:
                return 1
            if K and m is not None:
                if b <= j < b + 4:
                    return int(bool(m & (1 << (j - b))))
                if m & (1 << (j - x - 2)):
                    return 0
            return None
        if i in (x, x + 1):
            return int(j == b + 5 or j == b + 4 and i == x)
        if j >= b + 4:
            return None
        if i < x + 5:
            return int(j == b + i - x - 2)
        if refined and j == b:
            return int(i == x + 5)
        if l == 2 and j == b + 3:
            return 1
        return None

    autos = []
    for p in permutations(range(3)):
        if l == 1 and p[0]:
            continue
        if m is not None and any(
            bool(m & (1 << i)) != bool(m & (1 << p[i])) for i in range(3)
        ):
            continue
        g = list(range(len(n)))
        for start in [0, x + 2, b]:
            g[start : start + 3] = [start + h for h in p]
        assert all(n[i] == n[g[i]] for i in g)
        assert all(relation(i, j) == relation(g[i], g[j]) for i in g for j in g)
        autos.append(g)
    z = Cover(n, c, relation, autos)
    z.build()
    return z


def cases():
    for l, k, h in [(1, 1, 1), (1, 2, 1), (2, 2, 1), (1, 2, 2)]:
        yield f"Xsecond{l}{k}{h}", dict(l=l, k=k, h=h)
    for m in (3, 9, 7, 11):
        yield f"Xsmall21_{m}", dict(l=2, k=1, h=1, m=m)
    for k, h in ((1, 2), (1, 3), (2, 3)):
        for number in (1, 2):
            for common in range(min(k, number) + 1):
                yield (
                    f"Xrefine{k}{h}{number}{common}",
                    dict(l=1, k=k, h=h, number=number, common=common),
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    certs = {} if args.generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for name, options in cases():
        z = system(**options)
        if args.generate:
            import joint_solve as js

            dual = js.solve(z, {}, eps=1e-8, shift=True, reg=1e-6)
            js.polish(z, {}, dual)
            certs[name] = js.round_dual(z, dual, 10**11, target=False)
        verify(z, certs[name])
    assert set(certs) == {name for name, _ in cases()}
    print("Certificates checked", len(certs))
    if args.generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
