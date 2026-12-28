"""Direct checks of neighborhood frame entries on H33 and its splits."""

from collections import Counter, defaultdict

from control import asymmetric_h33, h33, refined_h33
from control_full import instance
from control_joint import verify
from joint_neighbor_frame import Data, apply, frame_block


def direct(data, s, mode, threshold):
    G = data.G
    D = G[-1][-1]
    shapes = data.sizes
    samples = []
    labels = set()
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
                if threshold:
                    d = tuple(int(k >= threshold) for k in d)
                classes[x, d].add(i)
        labels.update(classes)
        samples.append((ctx, classes))
    labels = sorted(labels)
    keep = [k for x in range(3) for k in [j for j in labels if j[0] == x][:-1]]
    cols = [(i, x) for x in range(3) for i in keep]
    extra = [(i, x) for x in range(2) for i in [None] + keep] if cols else []
    F = Counter()
    for ctx, classes in samples:
        n = {i: len(classes[i]) for i in labels}
        n[None] = 1
        counts = {}
        deficit = {}
        for x, c in enumerate(ctx):
            for j in c:
                cand = data.E[j]
                for i in labels:
                    counts[j, i] = len(
                        classes[i].intersection({j} if x == i[0] else cand)
                    )
                deficit[j] = 10 * D - 90 * G[j][j]
            if shapes[x] in shapes[:x]:
                continue
            main = [i for i in labels if i[0] == x or i in keep]
            for j in c:
                v = [counts[j, i] for i in main] + [n[i] for i in keep]
                for u, h in enumerate(v):
                    for w, k in enumerate(v):
                        F[x, u, w] += D * deficit[j] * h * k

        vectors = {}
        state = {}
        for i, x in cols:
            r = (90 + len(ctx[x]) // 2) // len(ctx[x])
            q = sum(counts[j, i] for j in ctx[x])
            vec = {j: 90 * counts[j, i] for j in ctx[x]}
            vec[-1] = -r * q
            vectors[i, x] = vec
            state[i, x] = sum(b * G[j][-1] for j, b in vec.items())
        for i, x in extra:
            state[(i, x), "extra"] = 10 * n[i] * D

        def products(
            u, v, vectors=vectors, ctx=ctx, deficit=deficit, counts=counts, state=state
        ):
            i, x = u
            k, y = v
            dot = sum(
                a * b * G[j][l]
                for j, a in vectors[u].items()
                for l, b in vectors[v].items()
            )
            residual = 0
            if x == y:
                c = ctx[x]
                for j in c:
                    for l in c:
                        if j < l:
                            residual += (
                                deficit[j]
                                * deficit[l]
                                * (counts[j, i] - counts[l, i])
                                * (counts[j, k] - counts[l, k])
                            )
            return D * dot - state[u] * state[v], residual

        for u, i in enumerate(cols + extra):
            x = i[1]
            b = state[i] if u < len(cols) else state[i, "extra"]
            for v, j in enumerate(cols + extra):
                y = j[1]
                e = state[j] if v < len(cols) else state[j, "extra"]
                if u < len(cols) and v < len(cols):
                    pure, residual = products(i, j)
                else:
                    pure = residual = 0
                for H in (41, 60):
                    F[H, u, v] += (
                        ((H if x == y else 0) - 20) * pure
                        + (60 - H) * residual
                        + (40 if x == y else -20) * b * e
                    )
    return F


def compare(s, data, values, mode, threshold):
    start = len(s.blocks)
    apply(s, mode, threshold=threshold, lift=True)
    t = Data(s, mode, threshold, False)
    blocks = dict(
        zip(
            [i for i, a in enumerate(s.context_sizes) if a not in s.context_sizes[:i]]
            + [60],
            s.blocks[start:],
        )
    )
    # Test the 41 coefficients too. We check the identity only here,
    # never impose this frame bound on the larger controls.
    blocks[41] = frame_block(t, 41, True)
    check = direct(data, s, mode, threshold)
    count = 0
    for target, block in blocks.items():
        for i, row in enumerate(block):
            for j, form in enumerate(row):
                z = sum(values[k] * v for k, v in form.items())
                assert (
                    z * len(s.aut) * data.G[-1][-1] ** 2
                    == values[0] * check[target, i, j]
                ), (s.context_sizes, mode, threshold, target, i, j)
                count += 1
    assert count == len(check)
    print(s.context_sizes, mode, threshold, count, "entries", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for case in h33, asymmetric_h33, refined_h33:
        data, s, values = instance(*case())
        for mode, threshold in (("full", None), ("side", None), ("full", 4)):
            compare(s, data, values, mode, threshold)
        verify(s, values)
