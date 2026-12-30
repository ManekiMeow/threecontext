"""Audit the six companion refinements in which b1 sees all of E."""

import gzip
import json
from itertools import combinations

import six_companion_full as proof
from audit_across import conditions
from audit_five import expand, unique
from audit_mixed import matrix


def partitions():
    """Place Z inside J, disjoint from K by the preceding companion result."""
    expected = set()
    for d_t, d_b in ((4, 4), (4, 3), (5, 3)):
        K = set(range(d_t - 3))
        outside = set(range(7)) - K
        # The star has three neighbors in Y and at most five in T.
        for degree in range(3, 6):
            for J in combinations(outside, degree - 3):
                # The b1 list in A contains the entire star list, so
                # reverse inclusion gives Z inside J. b1 misses y1.
                for size in range(len(J) + 1):
                    for Z in combinations(J, size):
                        if 2 + len(Z) < 3:
                            continue
                        assert K.isdisjoint(Z)
                        expected.add((len(K), 6 - d_b, len(Z)))
    return expected


def contacts(k, h, number):
    """Specify only complete contacts and absences between named groups."""
    Y = ("y1", "y2", "y3")
    D = ("d1", "d2", "d3")
    U = ("b1", "b2", "b3", "star")
    T = {**dict.fromkeys(Y, 1), "K": k, "Z": number, "rest": 7 - k - number}
    A = {"x": 1, "companion": 1, **dict.fromkeys(D, 2)}
    A["E"] = 11 - sum(A.values())
    B = {**dict.fromkeys(U, 1), "H": h, "shared": 6 - h}
    assert A["E"] == 3 and min(T.values()) > 0
    active = [
        ("x", T, set(Y)),
        ("x", B, {"H", "shared"}),
        ("companion", T, set(Y) | {"K"}),
        ("companion", B, {"shared"}),
        ("K", {"shared": 1}, set()),
        ("star", A, {"E"}),
        ("b1", A, {"d1", "E"}),
        ("b1", T, {"y2", "y3", "Z"}),
    ]
    for y, row, b in zip(Y, D, U[:3], strict=True):
        active.append((y, A, {"x", "companion", row}))
        active.append((y, B, set(U) - {b}))
        active.append((row, dict.fromkeys(U), {b}))
    if k == 1:
        # All missing contacts of the companion to H need witnesses in K.
        active.append(("H", {"K": k}, {"K"}))

    # K misses the star. When |Z|=2, all five available slots are taken.
    star_targets = dict(T)
    if 3 + number < 5:
        del star_targets["rest"]
    active.append(("star", star_targets, set(Y) | {"Z"}))

    # Each member of Z misses x, its companion and all A-neighbors
    # of b1. Meeting another b_i would eliminate a second D_i, leaving
    # only two possible A-neighbors.
    unavailable = {"x", "companion", "d1", "E"}
    active.append(("Z", dict.fromkeys(unavailable), set()))
    for d, b in zip(D[1:], U[1:3], strict=True):
        assert sum(A[a] for a in A if a not in unavailable | {d}) < 3
        active.append(("Z", {b: 1}, set()))
    return matrix(T, A, B, active)


def main():
    from verify import residual

    if not __debug__:
        raise RuntimeError("Enable assertions")
    expected = partitions()
    options = list(proof.cases())
    assert len(expected) == len(options) == len(dict(options)) == 6
    with gzip.open(proof.FILE, "rt") as file:
        data = json.load(file, object_pairs_hook=unique)
    values = []
    checked = 0
    for k, h, number in sorted(expected):
        name = f"XEfull{k}{h}{number}0"
        assert dict(options)[name] == {"k": k, "h": h, "number": number}
        model = proof.system(k, h, number)
        checked += conditions(model, *contacts(k, h, number), order=(10, 11, 10))
        cert = data.pop(name)
        row = expand(model, cert)
        c, v = residual(model, cert)
        assert row == [c] + [v.get(i, 0) for i in range(1, len(model.ids))], name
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
