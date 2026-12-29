"""Entry checks for centered terminal sums after projecting off each endpoint."""

from collections import defaultdict
from itertools import permutations

import joint_terminal_projection as test
from control import asymmetric_h33, h33, psd_rank, refined_h33
from control_full import instance


def direct(data, o):
    g, e = data.G, data.E
    result = defaultdict(int)

    def gram(values, factor):
        entries = {k: [(i, u) for i, u in v.items() if u] for k, v in values.items()}
        for k, v in entries.items():
            row = [sum(u * g[i][j] for i, u in v) for j in range(len(g))]
            for h, w in entries.items():
                result[k, h] += factor * sum(row[j] * x for j, x in w)

    for order in permutations(range(3)):
        if tuple(data.sizes[j] for j in order) != o:
            continue
        a, b, c = (set(data.C[j]) for j in order)
        totals = defaultdict(lambda: defaultdict(int))
        for z in b:
            current = defaultdict(lambda: defaultdict(int))
            for side, (group, other) in enumerate(((a, c), (c, a))):
                for i in e[z] & group:
                    label = (side, len(e[i] & b), len(e[i] & other))
                    columns = (
                        data.vec([data.state]),
                        data.vec([i]),
                        data.vec(e[i] & b),
                        data.vec(e[i] & other),
                        data.vec(b, root=i),
                    )
                    for k, col in enumerate(columns):
                        value = current[label, k]
                        for j, x in col:
                            value[j] += x
                        q, r = divmod(sum(g[z][j] * x for j, x in col), g[z][z])
                        assert not r
                        value[z] -= q
                        assert sum(g[z][j] * x for j, x in value.items()) == 0
            gram(current, len(b))
            for key, col in current.items():
                for j, x in col.items():
                    totals[key][j] += x
        gram(totals, -1)
    return result


def check(sizes, gram):
    data, s, values = instance(sizes, gram)
    den = data.L**2 * data.G[-1][-1] * len(s.aut)

    def ev(form):
        return sum(c * values[j] for j, c in form.items())

    count = 0
    for o in s.views:
        if o[0] > o[2]:
            continue
        full = direct(data, o)
        for width, mode in enumerate(("context", "degree", "full"), 1):
            reduced = defaultdict(int)
            for ((x, i), (y, j)), value in full.items():
                reduced[(x[:width], i), (y[:width], j)] += value
            labels, matrix = test.matrix(s, o, mode)
            actual = [[ev(f) * den for f in line] for line in matrix]
            expected = [[10 * values[0] * reduced[i, j] for j in labels] for i in labels]
            assert actual == expected, (sizes, o, mode)
            psd_rank(actual)
            count += len(labels) ** 2
    assert len(s.ids) == len(values)
    print(sizes, "entries", count, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active.")
    for case in h33, asymmetric_h33, refined_h33:
        check(*case())
