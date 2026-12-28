"""Check the terminal-degree Grams against weighted outer products on H33."""

from itertools import permutations

import joint_terminal
from control import assignment, asymmetric_h33, h33, observe, psd_rank, refined_h33
from unequal import build


def direct(data, orders, keys):
    e, g = data.E, data.G
    out = [[0] * len(keys) for _ in keys]
    for order in orders:
        a, b, c = (set(data.C[j]) for j in order)
        for z, w in permutations(b, 2):
            q = 10 * g[-1][-1] - 90 * g[z][z]
            assert q >= 0
            vec = []
            for side, degree, kind in keys:
                if side == 2:
                    vec.append(int((len(e[z] & a), len(e[z] & c)) == degree))
                    continue
                group, other = (a, c) if side == 0 else (c, a)
                vec.append(
                    sum(
                        (len(e[i] & b), len(e[i] & other)) == degree and (kind == "w" or z in e[i])
                        for i in e[w] & group
                    )
                )
            for i, x in enumerate(vec):
                if x:
                    for j, y in enumerate(vec):
                        out[i][j] += x * y * q
    psd_rank(out)
    return out


def check(sizes, gram):
    named, orders, records = observe(sizes, gram)
    s = build(sizes, records)
    values, _ = assignment(named, orders, s)
    den = named.data.G[-1][-1] * len(s.aut)

    def ev(form):
        return sum(values[j] * x for j, x in form.items())

    for common in (False, True):
        s.blocks = []
        joint_terminal.apply(s, common_only=common)
        assert len(values) == len(s.ids)
        blocks = iter(s.blocks)
        for o in s.views:
            if o[0] > o[2]:
                continue
            keys, matrix = joint_terminal.matrix(s, o, common_only=common)
            assert matrix == next(blocks)
            expected = direct(named.data, orders[o], keys)
            assert [[den * ev(f) for f in line] for line in matrix] == [
                [values[0] * t for t in line] for line in expected
            ], (sizes, o, common)
        assert next(blocks, None) is None
        print(sizes, "common only", common, "orders", [len(m) for m in s.blocks], flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active.")
    for case in h33, asymmetric_h33, refined_h33:
        check(*case())
