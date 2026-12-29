"""Entry-by-entry checks for rooted neighbor and state-count matrices."""

from collections import Counter, defaultdict

from control import asymmetric_h33, h33, refined_h33
from control_full import instance
from control_joint import verify
from joint_neighbor_root import apply


def compare(s, data, values, mode, threshold):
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
    F = Counter()
    for ctx, classes in samples:
        counts = {i: len(classes[i]) for i in keep}
        vectors = []
        for x, c in enumerate(ctx):
            for i in keep:
                vectors.append(
                    [
                        (
                            j,
                            10
                            * len(
                                classes[i].intersection({j} if x == i[0] else data.E[j])
                            ),
                        )
                        for j in c
                    ]
                )
            if shapes[x] in shapes[:x]:
                continue
            for j in c:
                marks = [D, 10 * G[j][j]] + [
                    10 * sum(G[l][l] for l in data.E[j].intersection(h))
                    for y, h in enumerate(ctx)
                    if x != y
                ]
                v = [
                    k if j in classes[i] else 0
                    for i in labels
                    if i[0] == x
                    for k in marks
                ]
                v.extend(D * counts[i] for i in keep)
                v.extend(
                    D * len(classes[i].intersection(data.E[j]))
                    for i in keep
                    if i[0] != x
                )
                for u, h in enumerate(v):
                    for w, k in enumerate(v):
                        F[x, u, w] += h * k
        if vectors:
            vectors.extend([[(-1, 10)]] + [[(-1, 10 * counts[i])] for i in keep])
            for i, u in enumerate(vectors):
                for j, v in enumerate(vectors):
                    F[3, i, j] += D * sum(a * b * G[k][l] for k, a in u for l, b in v)

    start = len(s.blocks)
    apply(s, mode, threshold=threshold)
    targets = [i for i, a in enumerate(shapes) if a not in shapes[:i]] + (
        [3] if keep else []
    )
    count = 0
    for target, block in zip(targets, s.blocks[start:], strict=True):
        for i, row in enumerate(block):
            for j, form in enumerate(row):
                z = sum(values[k] * v for k, v in form.items())
                assert z * len(s.aut) * D**2 == values[0] * F[target, i, j], (
                    shapes,
                    mode,
                    threshold,
                    target,
                    i,
                    j,
                )
                count += 1
    assert count == len(F)
    print(shapes, mode, threshold, count, "entries", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for case in h33, asymmetric_h33, refined_h33:
        data, s, values = instance(*case())
        for mode, threshold in (("full", None), ("side", None), ("full", 4)):
            compare(s, data, values, mode, threshold)
        verify(s, values)
