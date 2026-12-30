"""Rebuild the 2-222 companion partitions at b_* and check both integer expansions."""

import gzip
import json
from collections import Counter
from itertools import combinations

import six_companion_star as proof
from audit_across import conditions
from audit_five import expand, unique
from audit_mixed import matrix


def partitions():
    """Place J on the seven positions outside Y after fixing the companion list."""
    remaining = set(range(7))
    for k in (1, 2):
        K = set(range(k))
        for h in (2, 3):
            # b_* already sees all three of Y. No second six into a ten.
            for degree in range(3, 6):
                for J in combinations(remaining, degree - 3):
                    common = len(K.intersection(J))
                    if (k, h) == (2, 2) or common:
                        cells = Counter((i in K, i in J) for i in remaining)
                        yield (
                            (k, h, len(J), common),
                            dict(sorted(cells.items(), reverse=True)),
                        )


def contacts(cells, h):
    """Recover every imposed contact from the lists, including forced absences."""
    Y = ("y1", "y2", "y3")
    U = ("b1", "b2", "b3", "star")
    D = ("d1", "d2", "d3")
    T = dict.fromkeys(Y, 1) | cells
    A = {"x": 1, "companion": 1, **dict.fromkeys(D, 2)}
    A["E"] = 11 - sum(A.values())
    B = {**dict.fromkeys(U, 1), "H": h, "shared": 6 - h}
    K = {c for c in cells if c[0]}
    J = {c for c in cells if c[1]}

    active = [
        ("x", T, set(Y)),
        ("x", B, {"H", "shared"}),
        ("companion", T, set(Y) | K),
        ("companion", B, {"shared"}),
        ("star", T, set(Y) | J),
    ]
    # Each D_i hits exactly b_i inside U. Only E can meet b_* in A,
    # so all three members are forced. Consequently J is disjoint from E's lists.
    assert A["E"] == 3
    active.append(("star", A, {"E"}))
    for y, d, b in zip(Y, D, U[:3], strict=True):
        active.append((y, A, {"x", "companion", d}))
        active.append((y, B, set(U) - {b}))
        active.append((d, dict.fromkeys(U), {b}))
    active.append(("E", dict.fromkeys(J), set()))

    # A member of K cannot see a B-neighbor of the companion. Every
    # missing companion-H pair needs a witness in K, unique if |K|=1.
    active.append(("shared", dict.fromkeys(K), set()))
    if sum(T[c] for c in K) == 1:
        active.append(("H", dict.fromkeys(K), K))
    return matrix(T, A, B, active)


def main():
    from verify import residual

    if not __debug__:
        raise RuntimeError("Enable assertions")
    expected = {}
    for params, cells in partitions():
        previous = expected.setdefault(params, cells)
        assert previous == cells
    assert len(expected) == 13
    claimed = list(proof.cases())
    assert len(claimed) == len(expected)
    options = dict(claimed)
    with gzip.open(proof.FILE, "rt") as file:
        data = json.load(file, object_pairs_hook=unique)
    values = []
    checked = 0
    for (k, h, number, common), cells in sorted(expected.items()):
        name = f"Xstar{k}{h}{number}{common}"
        assert options[name] == {"k": k, "h": h, "number": number, "common": common}
        model = proof.system(k, h, number, common)
        checked += conditions(model, *contacts(cells, h), order=(10, 11, 10))
        cert = data.pop(name)
        row = expand(model, cert)
        c, v = residual(model, cert)
        assert row == [c] + [v.get(i, 0) for i in range(1, len(row))], name
        values.append(c + 10 * sum(map(abs, row[1:])))
    assert not data and max(values) < 0
    print(
        len(values),
        "certificates,",
        checked,
        "column pairs, largest upper bound",
        max(values),
    )


if __name__ == "__main__":
    main()
