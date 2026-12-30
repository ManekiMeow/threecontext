"""Recompute both marked walk tallies from individual triples."""

from collections import Counter
from itertools import permutations
from math import lcm

import joint_walk
from control import asymmetric_h33, h33, refined_h33
from control_full import instance


def check(sizes, gram):
    data, system, values = instance(sizes, gram)
    G, E = data.G, data.E
    den = G[-1][-1]
    scale = lcm(data.L, den)
    ref = Counter()
    for A, T, B in permutations(map(set, data.C)):
        o = len(A), len(T), len(B)
        for x in A:
            d = len(E[x] & T), len(E[x] & B)
            t = 10 * G[x][x]
            marks = [scale * den, scale * t, (scale // den) * t * t]
            for group in (T, B):
                marks.append(10 * scale * sum(G[y][y] for y in E[x] & group))
            marks.append(None)
            marks.append(10 * sum(G[x][y] ** 2 * (scale // G[y][y]) for y in B))
            for y in E[x] & T:
                for z in E[y] - {x}:
                    path = "back" if z in A else "across"
                    assert z in A or z in B
                    for j, name in enumerate(joint_walk.NAMES):
                        if j == 5 or (j == 6 and z in B):
                            continue
                        ref[o, d, path, name] += marks[j]
    keys = set()
    for key, x, y in joint_walk.sides(system):
        assert key not in keys
        keys.add(key)
        for row in (x, y):
            val = sum(values[i] * v for i, v in row.items())
            assert (
                den * scale * len(system.aut) * key[0][0] * val == values[0] * ref[key]
            ), key
    assert keys.issuperset(ref)
    assert len(system.ids) == len(values)
    print(sizes, len(keys), "walk identities, both sides verified", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for case in h33, asymmetric_h33, refined_h33:
        check(*case())
