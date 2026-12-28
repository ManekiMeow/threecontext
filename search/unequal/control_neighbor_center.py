"""Verify every centered count and mass coefficient as a sum of differences."""

from collections import Counter, defaultdict
from itertools import combinations

from control import asymmetric_h33, h33, refined_h33
from control_full import instance
from control_joint import verify
from joint_neighbor_center import apply, centered, columns
from joint_population import rows


def check_entries(data, s, values, mode):
    D = data.G[-1][-1]
    direct = Counter()
    for order in s.aut:
        ctx = [data.C[h] for h in order]
        classes = defaultdict(set)
        for x, members in enumerate(ctx):
            for i in members:
                d = tuple(
                    len(data.E[i].intersection(c)) for y, c in enumerate(ctx) if y != x
                )
                if mode == "side":
                    d = tuple(max(2, min(k, 4)) for k in d)
                classes[x, d].add(i)
        for x, c in enumerate(ctx):
            local = {}
            for i in c:
                col = Counter()
                for h, members in classes.items():
                    part = members.intersection({i} if x == h[0] else data.E[i])
                    col[h, 0] = D * len(part)
                    col[h, 1] = 10 * sum(data.G[j][j] for j in part)
                local[i] = col
            for i, j in combinations(c, 2):
                vec = {k: v - local[j][k] for k, v in local[i].items()}
                for k, v in vec.items():
                    for l, w in vec.items():
                        direct[x, k, l] += v * w

    count = 0
    gram, _ = rows(s, "full")
    start = len(s.blocks)
    apply(s, mode)
    for x, a in enumerate(s.context_sizes):
        F = centered(s, x, mode, gram)
        keys = sorted({i for i, j in F})
        for i in keys:
            for j in keys:
                z = sum(values[t] * v for t, v in F[i, j].items())
                assert z * D**2 * len(s.aut) == values[0] * direct[x, i, j], (x, i, j)
                count += 1
        if a not in s.context_sizes[:x]:
            cols = columns(x, F, mode)
            for i, k in enumerate(cols):
                for j, l in enumerate(cols):
                    z = sum(values[t] * v for t, v in s.blocks[start][i][j].items())
                    assert z * D**2 * len(s.aut) == values[0] * direct[x, k, l]
            start += 1
    assert start == len(s.blocks)
    print(s.context_sizes, mode, count, "centered entries", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for case in h33, asymmetric_h33, refined_h33:
        data, s, values = instance(*case())
        for mode in ("full", "side"):
            check_entries(data, s, values, mode)
        verify(s, values)
