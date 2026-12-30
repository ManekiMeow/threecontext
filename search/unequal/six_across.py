"""A six between tens has only three neighbors in the eleven. See SIX_ACROSS.md."""

import argparse
import gzip
import json
from itertools import combinations_with_replacement, permutations
from pathlib import Path

from six_from_eleven import Cover, verify

FILE = Path(__file__).with_suffix(".json.gz")


def cases():
    for m in (3, 4):
        for s in range(3 if m == 3 else 1, 7):
            for t in combinations_with_replacement(range(max(1, 3 - s), 5), m):
                g = 10 - s - sum(t)
                if g < max(3 if m == 3 else 0, 3 - min(t)):
                    continue
                if m == 4 and s == 1:
                    splits = range(3, 7)
                elif m == 4 and s == 2 and t == (1, 1, 2, 2):
                    splits = (1, 2)
                else:
                    yield f"ac{m}{4 - m}{s}" + "".join(map(str, t)), m, s, t, 0
                    continue
                for k in splits:
                    yield f"simple{s}{k}", m, s, t, k


def system(m, s, t, k):
    # T = four y, optional k-element part Z, rest.
    # A = x, optional S minus x, D_i, E.
    # B = four missed positions, W.
    x = 5 + bool(k)
    d = x + 1 + (s > 1)
    e = d + m
    b = e + 1
    n = [1] * 4 + ([k] if k else []) + [7 - k]
    n += [1] + ([s - 1] if s > 1 else []) + list(t) + [10 - s - sum(t)]
    n += [1] * 4 + [6]
    groups = [range(x), range(x, b), range(b, b + 5)]
    assert min(n) > 0 and [sum(n[i] for i in a) for a in groups] == [11, 10, 10]
    ctx = {i: h for h, a in enumerate(groups) for i in a}

    def relation(i, j):
        i, j = sorted((i, j))
        if ctx[i] == ctx[j]:
            return 0
        if i < 4:
            # If m=3, the last y sees all four columns and only S.
            return int(
                x <= j < d
                or (i < m and j == d + i)
                or (b <= j < b + 4 and (i == m or j != b + i))
            )
        if i < x:
            if j == x:
                return 0
            if k and j == (e if s == 1 else x + 1):
                return int(i == 4)
            if k and s == 1 and i == 4 and b <= j < b + 4:
                return 0  # Z sees E, which sees all four columns
            return None
        if i < d:
            if j < b + 4:
                return 0
            return 1 if i == x else None
        if j == b + 4:
            return None
        if i < e:
            return int(i - d == j - b)
        if n[e] + (t[j - b] if j - b < m else 0) == 3:
            return 1
        return None

    autos = []
    for p in permutations(range(m)):
        if tuple(t[i] for i in p) != t:
            continue
        q = list(range(len(n)))
        for start in (0, d, b):
            q[start : start + m] = [start + i for i in p]
        assert all(n[i] == n[q[i]] for i in q)
        assert all(relation(i, j) == relation(q[i], q[j]) for i in q for j in q)
        autos.append(q)
    z = Cover(n, groups, relation, autos)
    z.build()
    return z


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    generate = parser.parse_args().generate
    if not __debug__:
        parser.error("run with assertions enabled")
    certs = {} if generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for name, m, s, t, k in cases():
        print(name)
        z = system(m, s, t, k)
        if generate:
            import joint_solve as js

            dual = js.solve(z, {}, eps=1e-8, shift=True, reg=1e-6 if k else 1e-8)
            js.polish(z, {}, dual)
            certs[name] = js.round_dual(z, dual, 10**11, target=False)
        verify(z, certs[name])
    assert len(certs) == 15
    if generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
