"""Direct exact checks of the tensor blocks on H33 and its splits."""

from collections import defaultdict
from functools import cache

import joint_tensor
from control import asymmetric_h33, h33, psd_rank, refined_h33
from control_full import instance


def check(sizes, gram):
    data, s, values = instance(sizes, gram)
    G, L = data.G, data.L
    m = G[-1]
    D = m[-1]
    den = (L * D) ** 2

    # Direct action of S on the f_i, coefficients scaled by LD.
    W = [
        [(h, 2 * G[i][h] * (L // m[h]) * D) for h in n]
        + [(i, -L * D), (-1, -3 * m[i] * L)]
        for i, n in enumerate(data.E)
    ]

    @cache
    def ops(order, i, j):
        # Entries on the unnormalized vectors f_i, scaled by den.
        I = G[i][j] * den
        J = (den // D) * m[i] * m[j]
        S2 = sum(x * y * G[k][h] for k, x in W[i] for h, y in W[j])
        assert i != j or S2 == I - 9 * J
        out = {("J", 0): J}
        for t, k in enumerate(order):
            P = sum(G[i][h] * G[j][h] * (den // m[h]) for h in data.C[k])
            out["P", t] = P - J
            out["Q", t] = I - P
            out["M", t] = S2
            out["N", t] = (sizes[t] - 9) * (I - J) - S2
        # The controls use the general frame bound 60.
        out["F", 0] = 20 * sum(out["Q", t] for t in range(3))
        sid = next(t for t, X in enumerate(data.C) if i in X)
        out["T", 0] = (40 if j in data.C[sid] else -20) * (I - J)
        return out

    for mode in ("full", "side", "four"):
        tables = joint_tensor.apply(s, mode)
        expected = defaultdict(int)
        for perm in s.aut:
            order = tuple(perm)
            ctx = [set(data.C[k]) for k in order]
            labels = {}
            for t, X in enumerate(ctx):
                for i in X:
                    d = tuple(len(data.E[i] & A) for y, A in enumerate(ctx) if y != t)
                    if mode == "side":
                        d = tuple(2 if x < 2 else min(x, 4) for x in d)
                    if mode == "four":
                        d = tuple(int(x > 3) for x in d)
                    labels[i] = t, d
            for i, u in labels.items():
                for j, v in labels.items():
                    z = ops(order, i, j)
                    factor = 100 * (L // m[i]) * (L // m[j])
                    for k in tables:
                        a, b = k
                        expected[k, u, v] += factor * z[a] * z[b]
        scale = den**2 * L**2 * len(s.aut)
        count = 0
        for key, (labels, M) in tables.items():
            B = [
                [sum(values[i] * x for i, x in row.items()) for row in line]
                for line in M
            ]
            for i, u in enumerate(labels):
                for j, v in enumerate(labels):
                    assert B[i][j] * scale == values[0] * expected[key, u, v], (
                        key,
                        u,
                        v,
                        sizes,
                        mode,
                    )
                    count += 1
            psd_rank(B)
        print(sizes, mode, len(tables), "Grams", count, "entries", flush=True)
    ops.cache_clear()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for f in h33, asymmetric_h33, refined_h33:
        check(*f())
