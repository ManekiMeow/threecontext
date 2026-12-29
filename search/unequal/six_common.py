"""Refine the profiles in SIX_FROM_ELEVEN.md using the contacts of b_1."""

import argparse
import gzip
import json
from pathlib import Path

from six_from_eleven import Cover, system, verify

FILE = Path(__file__).with_suffix(".json.gz")


def cases():
    for s, m in [(2, 3), (3, 2), (2, 2)]:
        yield s, m, 8 - s - m, None
        for e in range(2, 8 - s - m):
            for k in range(4):
                if (s, m, e) != (2, 2, 2) or k in (0, 3):
                    yield s, m, e, k


def trial(s, m, e, k):
    if k is None:
        # All of E sees b_1. Use the same groups as the original test.
        old = system(s, (1, 2, m), ())
        b = old.C[2].start

        def full(i, j):
            if sorted((i, j)) == [b - 1, b]:
                return 1
            return old.adj(i, j)

        model = Cover(old.n, old.C, full, old.autos)
        model.build()
        return model

    # 0..2 are y_i, 3 is the distinguished T group, 4 the remainder.
    # A has x (5), S minus x (6), D_i (7..9), E_1 (10), F (11).
    # B has b_i (12..14), b_* (15) and W (16).
    # Both D_2,D_3 use upper size m, allowing the swap even at m=3.
    a = 8 - s - m
    r = k or 1
    n = [1, 1, 1, r, 7-r, 1, s-1, 1, m, m, e, a-e, 1, 1, 1, 1, 6]
    groups = [range(5), range(5, 12), range(12, 17)]
    context = {i: c for c, J in enumerate(groups) for i in J}

    def relation(i, j):
        i, j = sorted((i, j))
        if context[i] == context[j]:
            return 0
        if i < 3:
            return int(j in (5, 6, 7+i) or 12 <= j < 16 and j != 12+i)
        if i == 3:
            if j in (5, 7, 10):
                return 0
            if j == 12:
                return 1
            if j == 15:
                return int(k == 0)
            if j == 11:
                if not k and a == 3:
                    return 0
                if k and a-e == 1:
                    return 1
            return None
        if i == 4:
            if j == 5 or k and j == 12:
                return 0
            return None
        if i < 7:
            if j < 16:
                return 0
            return 1 if i == 5 else None
        if j == 16:
            return None
        if i < 10:
            return int(j == i + 5)
        if j == 12:
            return int(i == 10)
        if j == 15 and a == 3:
            return 1
        return None

    q = list(range(17))
    for j in (1, 8, 13):
        q[j], q[j+1] = j+1, j
    assert all(n[i] == n[q[i]] for i in q)
    assert all(relation(i, j) == relation(q[i], q[j]) for i in q for j in q)
    model = Cover(n, groups, relation, [list(range(17)), q])
    model.build()
    if m == 3:
        model.pos.append(5 * model.one - 18 * model.p(8))
    return model


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    generate = parser.parse_args().generate
    certs = {} if generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for s, m, e, k in cases():
        name = f"{s}-12{m} {e} {k}"
        print(name)
        model = trial(s, m, e, k)
        if generate:
            import joint_solve as js
            from verify import residual
            for reg, iters in [(1e-6, 19 if k == 2 else 45), (1e-7, 30), (1e-8, 45)]:
                d = js.solve(model, {}, eps=1e-8, shift=True, reg=reg, maxiter=iters)
                js.polish(model, {}, d)
                cert = js.round_dual(model, d, 10**11, target=False)
                c, r = residual(model, cert)
                if c + 10 * sum(map(abs, r.values())) < 0:
                    break
            certs[name] = cert
        verify(model, certs[name])
    print("Certificates checked", len(certs))
    if generate:
        FILE.write_bytes(gzip.compress(json.dumps(certs, separators=(",", ":")).encode(),
                                       mtime=0))


if __name__ == "__main__":
    main()
