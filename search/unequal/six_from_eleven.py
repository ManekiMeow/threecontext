"""Directed degree six from an eleven in (10,10,11). See SIX_FROM_ELEVEN.md."""

import argparse
import gzip
import json
from itertools import combinations_with_replacement, permutations
from pathlib import Path

from seven_shadow import Model, verify

FILE = Path(__file__).with_suffix(".json.gz")
OPEN = {"2-122", "2-123", "2-222", "3-122"}


def profiles():
    for s in range(1, 6):
        for t in combinations_with_replacement(range(max(1, 3 - s), 5), 3):
            if s + sum(t) <= 8:
                yield f"{s}-" + "".join(map(str, t)), s, t


def masks_for(name):
    if name == "1-222":
        return [(9,), (11,), (7,), (3, 4), (3, 5), (1, 2, 4)]
    if name == "1-223":
        return [(9,), (12,), (11,), (3, 4), (5, 2), (3, 5), (5, 6), (1, 2, 4)]
    return [()]


class Cover(Model):
    def restricted_gram(self, cols, dep):
        if len(self.autos) > 1:
            return super().restricted_gram(cols, dep)
        # When there is no transposition just retain a principal block.
        keep = [i for i in cols if i not in dep]
        self.blocks.append([[self.gram(i, j) for j in keep] for i in keep])


def system(s, t, masks):
    # T = y_i, one z per listed mask, remainder.
    # A = x, optional group S minus x, D_i, E (split in the case (7,)).
    # B = b_i, b_*, W.
    split = masks == (7,)
    x = 4 + len(masks)
    d = x + 1 + (s > 1)
    e = d + 3
    b = e + 1 + split
    classes = [range(x), range(x, b), range(b, b + 5)]
    sizes = [1] * (x - 1) + [11 - x]
    sizes += [1] + ([s - 1] if s > 1 else []) + list(t)
    sizes += [3, 1] if split else [11 - s - sum(t)]
    sizes += [1, 1, 1, 1, 6]
    assert [sum(sizes[i] for i in J) for J in classes] == [10, 11, 10]
    context = {i: a for a, J in enumerate(classes) for i in J}

    def relation(i, j):
        i, j = sorted((i, j))
        if context[i] == context[j]:
            return 0
        if i < 3:
            return int(x <= j < d or j == d + i or b <= j < b + 4 and j != b + i)
        if i < x:
            if j == x:
                return 0
            if i == x - 1 or j == b + 4:
                return None
            mask = masks[i - 3]
            if j >= b:
                return int(bool(mask & (1 << (j - b))))
            if d <= j < e and mask & (1 << (j - d)):
                return 0
            if j >= e:
                if split:
                    return int(j == e)
                if mask & 8 and sizes[e] == 3:
                    return 0
            return None
        if i < d:
            if j != b + 4:
                return 0
            return 1 if i == x else None
        if j == b + 4:
            return None
        if i < e:
            return int(i - d == j - b)
        if split and j < b + 3:
            return int(i == e + 1)
        if not split and j == b + 3 and sizes[e] == 3:
            return 1
        return None

    autos = []
    for p in permutations(range(3)):
        if tuple(t[i] for i in p) != t:
            continue
        moved = [(m & 8) + sum(1 << p[i] for i in range(3) if m & (1 << i))
                 for m in masks]
        if sorted(moved) != sorted(masks):
            continue
        q = list(range(len(sizes)))
        for start in [0, d, b]:
            q[start:start+3] = [start + i for i in p]
        for j, m in enumerate(moved):
            q[3 + j] = 3 + masks.index(m)
        assert all(sizes[i] == sizes[q[i]] for i in q)
        assert all(relation(i, j) == relation(q[i], q[j]) for i in q for j in q)
        autos.append(q)
    model = Cover(sizes, classes, relation, autos)
    model.build()
    return model


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    generate = parser.parse_args().generate
    certs = {} if generate else json.loads(gzip.decompress(FILE.read_bytes()))
    tests = 0
    for name, s, t in profiles():
        if name in OPEN:
            continue
        for masks in masks_for(name):
            label = f"{name} {masks}"
            print(label)
            model = system(s, t, masks)
            if generate:
                import joint_solve as js
                from verify import residual
                for reg in (1e-8, 1e-7, 1e-6):
                    dual = js.solve(model, {}, eps=1e-8, shift=True, reg=reg)
                    js.polish(model, {}, dual)
                    cert = js.round_dual(model, dual, 10**11, target=False)
                    c, r = residual(model, cert)
                    if c + 10 * sum(map(abs, r.values())) < 0:
                        break
                certs[label] = cert
            verify(model, certs[label])
            tests += 1
    print("Certificates checked", tests)
    print("Remaining profiles", sorted(OPEN))
    if generate:
        FILE.write_bytes(gzip.compress(json.dumps(certs, separators=(",", ":")).encode(),
                                       mtime=0))


if __name__ == "__main__":
    main()
