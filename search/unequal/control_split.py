"""Check the split covariance Grams entry by entry on the positive controls."""

from collections import Counter
from itertools import permutations

from control_full import instance, verify, h33, asymmetric_h33, refined_h33
from joint_split import apply


def check(sizes, gram):
    data, s, values = instance(sizes, gram)
    G, E = data.G, data.E
    D = G[-1][-1]
    ref = Counter()
    start = len(s.blocks)
    columns = apply(s)
    for order in permutations(range(3)):
        o = tuple(sizes[k] for k in order)
        A, B, C = (set(data.C[k]) for k in order)
        for i in A:
            d = (len(E[i] & B), len(E[i] & C))
            lead = [
                10 * G[i][i],
                10 * sum(G[z][z] for z in E[i] & B),
                10 * sum(G[z][z] for z in E[i] & C),
            ]
            for j in B:
                k = (o, d, j in E[i])
                label = ((len(E[j] & A), len(E[j] & C)), len(E[i] & E[j] & C))
                v = lead + [10 * G[j][j]] + [D * int(key == label) for key in columns[k]]
                for x, p in enumerate(v):
                    for y, q in enumerate(v):
                        ref[k, x, y] += p * q
    count = 0
    for k, H in zip(columns, s.blocks[start:], strict=True):
        o, d, edge = k
        for x, row in enumerate(H):
            for y, e in enumerate(row):
                w = sum(c * values[j] for j, c in e.items())
                assert D**2 * len(s.aut) * o[0] * w == values[0] * ref[k, x, y], (k, x, y)
                count += 1
    assert count == len(ref)
    print(sizes, count, "entries", flush=True)
    verify(s, values)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Run without -O")
    for f in h33, asymmetric_h33, refined_h33:
        check(*f())
