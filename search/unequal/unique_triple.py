"""One triple on four columns across two tens. See UNIQUE_TRIPLE.md."""

import argparse
import gzip
import json
from itertools import permutations
from pathlib import Path

from seven_shadow import Model, total, verify

FILE = Path(__file__).with_suffix(".json.gz")
TESTS = ("mass", "apart", "two", "three")


def system(test):
    # The first context is a single unrestricted group. In the two tens
    # every displayed group except the last is a singleton.
    if test == "mass":
        groups = [range(1), range(1, 5), range(5, 10)]
        sizes = [9, 1, 1, 1, 7, 1, 1, 1, 1, 6]
    else:
        width = 8 if test == "apart" else 5
        groups = [range(1), range(1, 1+width), range(1+width, 1+2*width)]
        sizes = [9] + ([1] * (width-1) + [11-width]) * 2
    assert [sum(sizes[i] for i in J) for J in groups[1:]] == [10, 10]
    second = groups[2].start

    def relation(i, j):
        i, j = sorted((i, j))
        if i == 0:
            return 0 if j == 0 else None
        if i >= second or j < second:
            return 0
        u, v = i - 1, j - second
        if test == "mass":
            # Row u has the entire four-set except column u.
            return None if u == 3 else int(v < 4 and v != u)
        if test == "apart":
            # First three events on either side see three of positions 3..6.
            if u < 3:
                return int(3 <= v < 7 and v != 3+u)
            if v < 3:
                return int(3 <= u < 7 and u != 3+v)
            return None
        # The two triples meet with two or three matching noncontacts.
        missing = 2 if test == "two" else 3
        if u < 3 and v < 3:
            return int(u != v or u >= missing)
        if u < 3:
            return int(v == 3 and u < missing)
        if v < 3:
            return int(u == 3 and v < missing)
        return None

    starts = [1, second] + ([4, second+3] if test == "apart" else [])
    autos = []
    for p in permutations(range(3)):
        if test == "two" and p[2] != 2:
            continue
        q = list(range(len(sizes)))
        for start in starts:
            q[start:start+3] = [start+i for i in p]
        assert all(sizes[i] == sizes[q[i]] for i in q)
        assert all(relation(i, j) == relation(q[i], q[j]) for i in q for j in q)
        autos.append(q)

    # Every context has at least nine events. The unrestricted group uses
    # nine as a placeholder only. Remove its cap and trace block. No group
    # union test is made in a context containing just one group.
    model = Model(sizes, groups, relation, autos)
    model.build()
    model.blocks.pop(2)  # two main restrictions, then the trace of group 0
    mass_id = next(iter(model.p(0)))
    model.pos = [row for row in model.pos if not row.get(mass_id)]
    unused = {i for name, i in model.ids.items() if name[:2] == ("tr", 0)}
    assert all(unused.isdisjoint(row) for row in model.pos + model.eq)
    assert all(unused.isdisjoint(row) for B in model.blocks for line in B for row in line)
    if test == "mass":
        model.pos.append(11 * total(model.p(i) for i in (1, 2, 3)) - 3 * model.one)
    return model


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    generate = parser.parse_args().generate
    certs = {} if generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for label in TESTS:
        print(label)
        model = system(label)
        if generate:
            import joint_solve as js
            dual = js.solve(model, {}, eps=1e-8, shift=True, reg=1e-6, maxiter=22)
            js.polish(model, {}, dual)
            certs[label] = js.round_dual(model, dual, 10**11, target=False)
        verify(model, certs[label])
    if generate:
        FILE.write_bytes(gzip.compress(json.dumps(certs, separators=(",", ":")).encode(),
                                       mtime=0))


if __name__ == "__main__":
    main()
