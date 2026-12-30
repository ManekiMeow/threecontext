"""Reconstruct the companion profiles, contacts, Gram conditions and integer checks."""

import gzip
import json
from collections import Counter, defaultdict
from itertools import combinations

import six_companion as proof
from audit_across import conditions
from audit_five import expand, unique
from audit_mixed import matrix


def mask_types():
    """When k=h=1 the sole member of K sees H and a subset of U."""
    # The A-neighbors it may see are the companion, the three D groups
    # and E. Every E member sees the star since l=2.
    blocked = (2, 2, 2, 3)
    for count in range(5):
        if not 3 <= 1 + count <= 5:
            continue
        for hits in combinations(range(4), count):
            if 10 - sum(blocked[j] for j in hits) >= 3:
                yield (count, 3 in hits)


def refinements(k):
    """The first k positions are K. Place Z on the seven available positions."""
    for size in (1, 2):
        for Z in combinations(range(7), size):
            yield size, len(set(Z) & set(range(k)))


def coverage(cases):
    """Check completeness for each claimed (l,k,h), allowing either Z split."""
    branches = defaultdict(list)
    for _, opt in cases:
        key = opt["l"], opt["k"], opt["h"]
        if "m" in opt:
            assert key == (2, 1, 1) and 0 <= opt["m"] < 16
            assert "number" not in opt and "common" not in opt
            item = (opt["m"].bit_count(), bool(opt["m"] & 8))
        elif "number" in opt:
            assert key[0] == 1
            item = (opt["number"], opt["common"])
        else:
            assert "common" not in opt
            item = None
        branches[key].append(item)
    # Minimum degree three, the single six into tens, and distinct lists
    # give k=1,2 and h=1,2,3. We only replay the stated subcases.
    base = {(l, k, 1) for l in (1, 2) for k in (1, 2)} | {(1, 1, 2), (1, 2, 2)}
    assert branches.keys() == base | {(1, 1, 3), (1, 2, 3)}
    full = []
    for key, items in branches.items():
        if key == (2, 1, 1):
            required = set(mask_types())
        elif key == (1, 1, 2) or items != [None]:
            required = set(refinements(key[1]))
        else:
            required = {None}
        used = set(items)
        assert len(items) == len(used) and used == required, (key, items)
        full.append(key)
    return sorted(full)


def contacts(l, k, h, *, m=None, number=None, common=None):
    """Use complete lists on named groups. Unspecified contacts stay free."""
    K = set(range(k))
    Z = set()
    if number is not None:
        Z.update(range(common))
        Z.update(range(7 - (number - common), 7))
        assert len(Z) == number and len(K & Z) == common
    cells = Counter((i in K, i in Z) for i in range(7))
    Y = ("y1", "y2", "y3")
    D = ("d1", "d2", "d3")
    U = ("b1", "b2", "b3", "star")
    T = dict.fromkeys(Y, 1)
    T.update({key: cells[key] for key in sorted(cells, reverse=True)})
    A = {"x": 1, "companion": 1, "d1": l, "d2": 2, "d3": 2}
    rest = 11 - sum(A.values())
    if number is None:
        A["E"] = rest
    else:
        A.update({"E1": 2, "F": rest - 2})
    B = {**dict.fromkeys(U, 1), "H": h, "shared": 6 - h}
    assert min(T.values()) > 0 and min(A.values()) > 0 and min(B.values()) > 0

    # Active triples specify the exact list within the indicated groups.
    active = [
        ("x", T, set(Y)),
        ("x", B, {"H", "shared"}),
        ("companion", T, set(Y) | {c for c in cells if c[0]}),
        ("companion", B, {"shared"}),
    ]
    forced = {}
    for y, row, b in zip(Y, D, U[:3], strict=True):
        active.append((y, A, {"x", "companion", row}))
        active.append((y, B, set(U) - {b}))
        active.append((row, dict.fromkeys(U), {b}))
        forced[b] = {row}

    # Only E can meet the star. When l=2 every member must do so.
    if rest == 3:
        forced["star"] = {"E"}
        active.append(("star", A, forced["star"]))
    if number is not None:
        forced["b1"].add("E1")
        active.append(("b1", A, forced["b1"]))
        active.append(("b1", dict(cells), {c for c in cells if c[1]}))

    for c in cells:
        in_k, in_z = c
        known = set()
        if in_k:
            active.append((c, {"shared": 1}, set()))
            # Every member of K must meet H and conversely by maximality.
            if h == 1 or k == 1:
                active.append((c, {"H": 1}, {"H"}))
            if m is not None:
                known.update(b for i, b in enumerate(U) if m & (1 << i))
                active.append((c, dict.fromkeys(U), known))
        if in_z:
            known.add("b1")
            active.append((c, {"star": 1}, set()))
        # No triangle is allowed through any forced position in U.
        for b in known:
            active.append((c, dict.fromkeys(forced[b]), set()))
    return matrix(T, A, B, active)


def main():
    from verify import residual

    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = list(proof.cases())
    full = coverage(cases)
    with gzip.open(proof.FILE, "rt") as file:
        data = json.load(file, object_pairs_hook=unique)
    values = []
    checked = 0
    for name, options in cases:
        expected = contacts(**options)
        z = proof.system(**options)
        checked += conditions(z, *expected, order=(10, 11, 10))
        cert = data.pop(name)
        alt = expand(z, cert)
        c, v = residual(z, cert)
        assert alt == [c] + [v.get(i, 0) for i in range(1, len(alt))]
        values.append(c + 10 * sum(map(abs, alt[1:])))
    assert not data and max(values) < 0
    print("Covered (l,k,h)", full)
    print(
        len(values),
        "certificates,",
        checked,
        "column pairs, largest upper bound",
        max(values),
    )


if __name__ == "__main__":
    main()
