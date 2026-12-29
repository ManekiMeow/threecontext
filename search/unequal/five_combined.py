"""At most five low events in a ten, counting both directions. See FIVE_COMBINED.md."""

import argparse
import gzip
import json
from itertools import combinations_with_replacement
from pathlib import Path

from rowcaps import Form, System, total, verify  # isort: skip

# Importing rowcaps above adds the pinned degree30 directory to the path.
from verify_degree_two_star import local

FILE = Path(__file__).with_suffix(".json.gz")


def three_masks():
    # A row meets neither, the left endpoint or the right endpoint of each edge.
    # Per edge, exchange the endpoints to normalize the two rows' choices.
    for pairs in combinations_with_replacement(((0, 0), (1, 0), (0, 1), (1, 1), (1, 2)), 3):
        if pairs.count((1, 0)) < pairs.count((0, 1)):
            continue
        masks = tuple(sum(p[j] * 4**i for i, p in enumerate(pairs)) for j in (0, 1))
        if masks == (20, 20):
            bound = 8920
        elif masks in ((5, 16), (17, 36)):
            bound = 9003
        else:
            bound = 8989
        yield masks, bound


def tests():
    for mask in (1, 2):
        yield "path", (mask,), 5605
    for first in (0, 5):
        for second in (0, 1, 2, 5):
            yield "path", (first, second), 5605
    for masks, bound in three_masks():
        yield "three", masks, bound
    for mask in (0, 1, 5, 85):
        yield "four", (mask,), 7302
    for bits in combinations_with_replacement((0, 1, 2), 3):
        for last in (0, 1):
            mask = sum(t * 4**j for j, t in enumerate(bits)) + 64 * last
            yield "four", (21, mask), 7302


def model(shape, masks, bound):
    initial = {"path": (3, 6), "three": (3, 12, 48), "four": (3, 12, 48, 192)}[shape]
    k = len(initial)
    m = k + len(masks)
    n = max(initial).bit_length()
    names, eqs, target = local((masks, (), False), initial)
    o = System()

    def val(name):
        if name is None:
            return Form()
        return o.one if name == "state" else o.var(name)

    def convert(row):
        return total(v * val(name) for name, v in row.items())

    def mass(i):
        return 9 * val(("mass", i))

    o.blocks.append([[val(t) for t in row] for row in names])
    o.eq.extend(convert(q) for q in eqs)
    o.pos.append(-1 * convert(target))
    for i in range(m + n):
        o.pos.append(o.one - mass(i))
    for i in range(k):
        o.pos.append(9 * 2209 * o.one - 23425 * mass(i))
    X = total(mass(i) for i in range(k))
    if shape == "path":
        o.pos.append(9 * 1793 * o.one - 10000 * X)
    if shape == "three":
        score = 2 * (X + mass(k) + mass(k + 1))
    elif len(masks) == 1:
        score = X + 4 * mass(k)
    else:
        o.pos.append(mass(k) - mass(k + 1))
        score = X + mass(k) + 3 * mass(k + 1)
    o.pos.append(1000 * score - bound * o.one)
    return o


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    assert 4 * 9 * 2209 * 1000 < (9000 - 5605) * 23425
    assert 2 * 9 * 2209 * 1000 < (9000 - 7302) * 23425
    assert 4 * 9003 + 2 * 8989 < 6 * 9000
    assert 5 * 9003 + 8920 < 6 * 9000
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--generate", action="store_true")
    generate = p.parse_args().generate
    data = {} if generate else json.loads(gzip.decompress(FILE.read_bytes()))
    count = 0
    for test in tests():
        name = str(test)
        o = model(*test)
        if generate:
            from generate import round_dual, solve
            data[name] = round_dual(o, solve(o))
        verify(o, data[name])
        print(name, len(o.blocks[0]), "OK")
        count += 1
    print(count, "integer certificates verified")
    if generate:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(),
                                       mtime=0))


if __name__ == "__main__":
    main()
