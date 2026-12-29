"""Check the neighborhood Grams against explicit sums in labelled physical contexts."""

from collections import defaultdict, Counter
from fractions import Fraction
from joint_neighbors import table, neighbors, apply, weighted
from joint_quotient import clip
from control import asymmetric_h33, h33, refined_h33
from control_full import instance
from control_joint import verify


def check_entries(data, s, values, mode):
    dot = Counter()
    scalar = Counter()
    D = data.G[-1][-1]
    for order in s.aut:
        ctx = [data.C[h] for h in order]
        classes = defaultdict(set)
        for x, members in enumerate(ctx):
            for i in members:
                d = tuple(len(data.E[i].intersection(c)) for y, c in enumerate(ctx) if y != x)
                classes[x, clip(mode, d)].add(i)
        vectors = {None: [-1]}
        for h, members in classes.items():
            for y, c in enumerate(ctx):
                if y == h[0]:
                    vectors[h, y] = list(members)
                else:
                    vectors[h, y] = [j for i in members for j in c if i in data.E[j]]
        for k, u in vectors.items():
            for l, v in vectors.items():
                dot[k, l] += 10 * sum(data.G[i][j] for i in u for j in v)
        for x, c in enumerate(ctx):
            for i in c:
                col = {}
                for h, members in classes.items():
                    part = members.intersection({i} if x == h[0] else data.E[i])
                    col[h, 0] = D * len(part)
                    col[h, 1] = 10 * sum(data.G[j][j] for j in part)
                for k, v in col.items():
                    for l, w in col.items():
                        scalar[x, k, l] += v * w

    def ev(row):
        return Fraction(sum(values[j] * w for j, w in row.items()), values[0])

    count = 0
    G = table(s, mode)
    for k in {i for i, j in G}:
        for l in {i for i, j in G}:
            assert ev(G[k, l]) * D * len(s.aut) == dot[k, l], (k, l)
            count += 1
    for x in range(3):
        F = neighbors(s, x, mode)
        for k in {i for i, j in F}:
            for l in {i for i, j in F}:
                assert ev(F[k, l]) * D**2 * len(s.aut) == scalar[x, k, l], (x, k, l)
                count += 1
    print(s.context_sizes, mode, count, "entries", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for case in h33, asymmetric_h33, refined_h33:
        data, s, values = instance(*case())
        for mode in ("full", "side"):
            apply(s, mode)
            weighted(s, mode)
            check_entries(data, s, values, mode)
        verify(s, values)
