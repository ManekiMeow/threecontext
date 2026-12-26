"""Recompute both degree-group matrices on complex labelled data."""

from collections import defaultdict
from itertools import permutations

from audit_minimum import CONTEXTS, ONE, UNIT, E, vector, inner, averages, problem
from neighbour_sums import partition, apply


def check(s, vals, part):
    apply(s, part)
    classes = sorted({part(p.degree()) for p in s.rows(0)})
    for weighted, block in zip((True, False), s.blocks[-2:]):
        labels = [(a, d, k) for a in range(2) for d in classes for k in range(1 + weighted)]
        labels += [(2, d, 0) for d in classes]
        truth = [[0] * len(labels) for _ in labels]
        for A, B, C in permutations(CONTEXTS):
            for z in C:
                f = vector([z])
                data = defaultdict(list)
                q = part((len(E[z].intersection(A)), len(E[z].intersection(B))))
                data[2, q, 0] = f[:]
                for a, X, Y in [(0, A, B), (1, B, A)]:
                    for i in E[z].intersection(X):
                        d = part((len(E[i].intersection(Y)), len(E[i].intersection(C))))
                        data[a, d, 0].extend(f)
                        data[a, d, 1].extend(vector([z], i))
                for i, u in enumerate(labels):
                    for j, v in enumerate(labels):
                        val = (
                            inner(data[u], data[v])
                            if weighted
                            else UNIT * len(data[u]) * len(data[v])
                        )
                        truth[i][j] += val * (ONE // (60 * UNIT))
        for i, row in enumerate(block):
            for j, f in enumerate(row):
                assert truth[i][j] == sum(w * vals[k] for k, w in f.items()), (labels[i], labels[j])
        print(len(labels), "rows agree exactly")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    s = problem()
    gram, _, freq, energy, _, _ = averages(s)
    vals = {}
    for key, p in s.pairs.items():
        vals[next(iter(p.r))] = freq[key]
        for i, row in enumerate(p.g):
            for j, f in enumerate(row):
                if f:
                    ((idx, c),) = f.items()
                    vals[idx] = gram[key, i, j] // c
        if p.edges:
            vals[next(iter(s.energy[p.counts]))] = energy[p.counts]
    check(s, vals, partition)
    check(s, vals, lambda d: d)
