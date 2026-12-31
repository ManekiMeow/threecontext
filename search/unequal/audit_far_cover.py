"""Reconstruct the size-free Gram systems of FAR_COVER.md."""

import gzip
import json
from itertools import product

import far_cover as proof
from audit_across import linear, normalize
from audit_five import expand, unique
from audit_seven import check_entries


def check(a, b, z, *, shared=False):
    # x,y and each padded vacancy are singletons. All list sizes are free.
    A = ["x", "y", "other"]
    B = ["Bx", "By"] + (["Bxy"] if shared else []) + [f"b{i}" for i in range(a)]
    C = ["Cx", "Cy"] + (["Cxy"] if shared and a else []) + [f"c{i}" for i in range(b)]
    names = A + B + C
    context = {name: side for side in (A, B, C) for name in side}

    def value(x, y):
        if y in context[x]:
            return 0
        if x in ("x", "y"):
            return int(x in y[1:])
        if y in ("x", "y"):
            return value(y, x)
        if set(x[1:]) & set(y[1:]) & {"x", "y"}:
            return 0
        return None

    M = [[value(x, y) for y in names] for x in names]
    V = range(len(names))
    assert z.autos == [list(V)]
    assert z.C == [[names.index(x) for x in side] for side in (A, B, C)]
    assert [i for i in V if z.n[i] == 1] == [
        i for i, name in enumerate(names) if name[0] in "xybc"
    ]
    assert M == [[z.adj(i, j) for j in V] for i in V]
    count = check_entries(z, M)
    cols = [(i, i) for i in V] + [
        (i, h) for h, i in product(V, repeat=2) if M[i][h] != 0
    ]
    eq = []
    for side in z.C:
        eq.append(linear([(-1, {0: 1})] + [(1, z.gram((i, i), (i, i))) for i in side]))
        for h in V:
            if h in side:
                continue
            sources = [x for x in cols if x[1] == h and x[0] in side]
            for u in cols:
                eq.append(
                    linear(
                        [(-1, z.gram((h, h), u))] + [(1, z.gram(v, u)) for v in sources]
                    )
                )
    assert set(normalize(eq, True)) == set(normalize(z.eq, True))
    mass = linear(
        [(-1, {0: 1}), (9, z.gram((0, 0), (0, 0))), (9, z.gram((1, 1), (1, 1)))]
    )
    assert z.pos == [mass]
    # Identify an ordered principal submatrix without assuming a rank.
    (block,) = z.blocks
    found = []
    for x in cols:
        j = len(found)
        if block[j][j] == z.gram(x, x) and all(
            block[j][k] == z.gram(x, y) for k, y in enumerate(found)
        ):
            found.append(x)
            if len(found) == len(block):
                break
    assert len(found) == len(block)
    assert all(
        block[i][j] == z.gram(x, y)
        for i, x in enumerate(found)
        for j, y in enumerate(found)
    )
    return count, len(found)


def main():

    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = set(proof.CASES)
    assert cases == {(0, 5), (1, 3), (2, 2)}
    for a, b in product(range(6), repeat=2):
        if a + b <= 4 or not min(a, b) and a + b == 5:
            assert any(min(a, b) <= u and max(a, b) <= v for u, v in cases)
    verify_cases(proof, cases, False)
    import pair_cover

    assert set(pair_cover.CASES) == {(0, 3), (1, 2)}
    verify_cases(pair_cover, set(pair_cover.CASES), True)


def verify_cases(module, cases, shared):
    from verify import residual

    with gzip.open(module.FILE, "rt") as fp:
        data = json.load(fp, object_pairs_hook=unique)
    for a, b in sorted(cases):
        z = proof.system(a, b, shared=shared)
        checked, order = check(a, b, z, shared=shared)
        c = data.pop(module.key(a, b) if shared else f"{a}{b}")
        row = expand(z, c)
        k, v = residual(z, c)
        assert row == [k] + [v.get(i, 0) for i in range(1, len(z.ids))]
        upper = k + 10 * sum(map(abs, row[1:]))
        assert upper < 0
        print(
            (a, b),
            checked,
            "ordered column pairs, matrix order",
            order,
            "upper bound",
            upper,
        )
    assert not data


if __name__ == "__main__":
    main()
