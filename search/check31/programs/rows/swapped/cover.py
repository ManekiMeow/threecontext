"""Collect maximal graphs per case until the profile catalogue is covered as well as possible (greedy choice)."""
import json
import os
import subprocess
import sys

import numpy as np

import graphs
from graphs import HERE, graph
import joint_five


def profiles_of(ctx, edges):
    n = sum(map(len, ctx))
    E = np.zeros((n, n), bool)
    for i, j in edges:
        E[i, j] = E[j, i] = True
    import itertools

    out = set()
    for perm in itertools.permutations(range(3)):
        A, B, C = (ctx[k] for k in perm)
        o = (len(A), len(B), len(C))
        for i in A:
            for dest, J in enumerate((A, B)):
                for j in J:
                    if i == j:
                        continue
                    cnt = []
                    for Y in (A, B, C):
                        x, y = E[i, Y].copy(), E[j, Y].copy()
                        for k, e in enumerate(Y):
                            if e in (i, j):
                                x[k] = y[k] = False
                        cnt.append((int((x & ~y).sum()), int((y & ~x).sum()), int((x & y).sum())))
                    out.add((o, dest, bool(E[i, j]), tuple(cnt)))
    return out


def main(case, gen, first, last):
    path = os.path.join(HERE, "cover.json")
    store = json.load(open(path)) if os.path.exists(path) else {}
    rec = joint_five.records(case)
    have = set()
    got = store.get(case, [])
    for g in got:
        have |= profiles_of(*g)
    for seed in range(first, last):
        for kind in gen:
            g = graph(kind, seed, 800000)
            if not g:
                continue
            r = profiles_of(*g)
            if not r <= rec:
                continue
            if len(r - have) >= 3:
                have |= r
                got.append(g)
    print(case, "graphs", len(got), "profiles covered", len(have), "of", len(rec), flush=True)
    store[case] = got
    json.dump(store, open(path, "w"))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2].split(","), int(sys.argv[3]), int(sys.argv[4]))
