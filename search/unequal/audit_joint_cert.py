"""Independent integer arithmetic and index checks for the 17 restricted certificates.

Run python3 -B -S audit_joint_cert.py. See AUDIT_JOINT_CERT.md for scope.
The generated constraint matrices are shared. No solver or external package.
"""

import gc
import gzip
import json
from collections import Counter
from itertools import combinations_with_replacement, permutations, product
from math import comb
from pathlib import Path

from joint_cert import test as build_model

A = (10, 10, 11)
C = (11, 10, 10)
CASES = (
    "c44",
    "tt36",
    "tt31",
    "mixed72",
    "a44",
    "cycles3",
    "sum20",
    "sum16",
    "min11",
    "disp",
    "no_c44",
    "min12",
    "sum15",
    "no_a44",
    "tt34",
    "min13",
    "sum14",
)
FINAL = ("min13", "sum14")
INVENTORY = {
    # Inclusive bounds on q, upper bound on U.
    "no_c44": (10, 15, 34),
    "min12": (12, 15, 34),
    "sum15": (12, 15, 34),
    "no_a44": (12, 15, 34),
    "tt34": (13, 15, 34),
    "min13": (13, 14, 34),
    "sum14": (13, 14, 33),
}


def catalog(omit):
    """Direct Venn counts for degrees three or four, without the model's filters."""
    out = set()
    for order in set(permutations(A)):
        a, b, c = order

        def fits(size, union, common, limit=b + c - 11):
            # Zero rectangle between the union on one side and common list on the other.
            available = size - union
            return not common or (
                union + common <= limit
                and common <= comb(available, 3) + comb(available, 4)
            )

        for i, j, k, l in product((3, 4), repeat=4):
            if a in omit and i == j == 4:
                continue
            if not (b in omit and k == l == 4):
                # Distinct contexts. Zero common count is equivalent to adjacency.
                for h in range(min(j, l) + 1):
                    edge = h == 0
                    cells = ((0, k - edge, 0), (i - edge, 0, 0), (j - h, l - h, h))
                    out.add((order, 1, edge, cells))
            if a in omit and k == l == 4:
                continue
            # Same context. Lists are distinct. Inclusion reverses on the other side.
            for m, n in product(range(min(i, k) + 1), range(min(j, l) + 1)):
                if i == m == k or j == n == l:
                    continue
                if (i == m) != (l == n) or (k == m) != (j == n):
                    continue
                if fits(b, i + k - m, n) and fits(c, j + l - n, m):
                    cells = ((0, 0, 0), (i - m, k - m, m), (j - n, l - n, n))
                    out.add((order, 0, False, cells))
    return out


def populations(name):
    """Start with two decompositions of ten and compute the eleven by edge balance."""
    lo, hi, max_u = INVENTORY[name]
    tens = []
    for a, b, c in product(range(11), repeat=3):
        d = 10 - a - b - c
        if d >= 0 and b + d >= 3 and 32 <= 30 + c + d <= max_u:
            tens.append((a, b, c, d))
    for left, right in product(tens, repeat=2):
        if left > right or sum(left[2:]) != sum(right[2:]):
            continue
        if left[3] + right[3] > 3:
            continue
        q = sum(b + c + 2 * d for _, b, c, d in (left, right))
        if not lo <= q <= hi:
            continue
        v, w = (t[1] + t[3] - 3 for t in (left, right))
        for h in (0, 1):
            if name in FINAL and left[3] + right[3] + h:
                continue
            last = (11 - v - w + h, w - h, v - h, h)
            if min(last) >= 0:
                yield left + right + last


def list_domain(atoms):
    """Select multisets of classes independently in each of the two opposite contexts."""
    out = set()
    for atom in atoms:
        a, b, c, d = atom[8:]
        flipped = atom[4:8] + atom[:4] + (a, c, b, d)
        for n in (atom, flipped):

            def choose(side, degree, n=n):
                for picks in combinations_with_replacement(
                    range(4 * side, 4 * side + 4), degree
                ):
                    if all(picks.count(j) <= n[j] for j in picks):
                        yield picks

            for x, y, z in ((0, 1, 2), (2, 0, 1)):
                for i, (k, l) in enumerate(product((3, 4), repeat=2), 4 * x):
                    if n[i]:
                        for left, right in product(choose(y, k), choose(z, l)):
                            picks = (i,) + left + right
                            p = tuple(picks.count(j) for j in range(12))
                            for weight in ((0, 1), (10, -9)):
                                out.add(("degree_list", x, weight, p))
    return out


def check_families(s):
    """Reject coordinates outside the families with the bounds listed in the audit."""
    allowed = {
        "moment",
        "swap",
        "path_edge",
        "path_cov",
        "wedge_fourth",
        "wedge_second",
        "wedge_same",
        "wedge_cross",
        "inc_edge",
        "inc_nonedge",
        "inc_A",
        "pair_t2",
        "quotient",
        "tt_rescale",
        "rect",
        "rect_mix",
        "residual",
        "scatter",
        "inventory",
        "inventory_mass",
        "degree_list",
    }
    root = {
        "diag",
        "diag_mix",
        "r",
        "t",
        "q",
        "w",
        "y",
        "m",
        "K",
        "U",
        "k",
        "B",
        "C",
        "X",
        "qm",
        "mass_mix",
        "mass2",
        "qm_other",
    }
    for key in s.ids:
        if isinstance(key[0], tuple):
            assert key[0] in s.views
            if isinstance(key[1], str):
                assert key[1] in ("energy", "twice")
            else:
                assert type(key[2]) is int or key[2] in (
                    "r",
                    "norm",
                    "entry",
                    "cross",
                    "x",
                )
        elif key[0] == "joint":
            assert key[1] in ("square", "half_product", "half_second")
        elif key[0] == "spectral":
            if key[1] == "root":
                assert key[2] in root
            elif key[1] == "pair":
                assert key[2] in ("product", "norm", "mix", "path_norm", "path_mix")
            else:
                assert key[1] == "word"
        else:
            assert key[0] in allowed


def check_domains(s, name):
    assert s.context_sizes == A and s.one == {0: 1}
    assert sorted(s.ids.values()) == list(range(len(s.ids)))
    omit = (10, 11) if name in FINAL else (11,) if name in ("no_a44", "tt34") else ()
    actual = [
        (o, p.colours[1], bool(p.edges), p.counts)
        for o, v in s.views.items()
        for p in v.pairs.values()
    ]
    assert len(set(actual)) == len(actual) and set(actual) == catalog(omit)
    expected = set(populations(name)) if name in INVENTORY else set()
    inventories = {k[1]: j for k, j in s.ids.items() if k[0] == "inventory"}
    assert set(inventories) == expected
    free_masses = set()
    if name in FINAL or name == "tt34":
        for n in expected:
            for start in range(0, 12, 4):
                slots = range(start, start + 4)
                omitted = max(slots, key=n.__getitem__)
                for i in slots:
                    if n[i] and i != omitted:
                        free_masses.add(("inventory_mass", n, i))
    assert {k for k in s.ids if k[0] == "inventory_mass"} == free_masses
    if omit == (11,):
        # The catalog has no C44. Any still-indexed inventory with C44 has weight zero.
        assert {j: 1 for n, j in inventories.items() if n[11]} in s.eq
    lists = list_domain(expected) if name in FINAL else set()
    assert {k for k in s.ids if k[0] == "degree_list"} == lists


def check_hypothesis(s, name):
    """Reconstruct the last scalar row from the coordinate indices and marked profiles."""

    def freq(d, o=A):
        return s.ids["spectral", "root", "r", o, d]

    if name in ("min11", "min12", "min13", "sum14", "sum15", "sum16", "sum20"):
        sign = -1 if name.startswith("min") else 1
        row = {
            0: -sign * int(name[-2:]),
            freq((3, 4)): 20 * sign,
            freq((4, 3)): 20 * sign,
        }
        if name not in FINAL:
            row[freq((4, 4))] = 40 * sign
    elif name in ("c44", "no_c44"):
        row = {0: -2 if name == "c44" else -1, freq((4, 4), C): 11}
    elif name in ("tt31", "tt34", "tt36", "mixed72"):
        d = (3, 4) if name == "mixed72" else (4, 3)
        sign = -1 if name == "tt31" else 1
        k = {"tt31": 1, "tt34": 4, "tt36": 6, "mixed72": 6}[name]
        row = {0: -sign * k, freq(d): 10 * sign, freq((4, 4)): 10 * sign}
    elif name in ("a44", "no_a44"):
        row = {0: -4 if name == "a44" else -1, freq((4, 4)): 20}
    elif name == "cycles3":
        marks = Counter()
        for p in s.views[A].rows(0):
            if p.counts[1][2] == p.counts[2][2] == 3:
                marks.update(p.r)
        row = {0: -3, **{j: 90 * x for j, x in marks.items()}}
    else:
        assert name == "disp"
        row = {0: -18}
        for d in product((3, 4), repeat=2):
            row[s.ids["spectral", "root", "K", A, d]] = 800
            row[s.ids["spectral", "root", "q", A, d]] = -400
    assert s.pos[-1] == row


def check_units(s, name):
    """Only contraction words, unit projected Gram entries and common-cell products."""
    if name not in INVENTORY:
        assert not hasattr(s, "unit_cols")
        return
    cols = set()
    for key, j in s.ids.items():
        if key[:2] == ("spectral", "word"):
            assert len(key) == 5 and set(key[-1]) <= set("abc")
        elif key[0] == "inc_A":
            assert len(key) == 5 and 1 <= key[-2] <= key[-1] <= 8
        elif (
            name != "no_c44"
            and isinstance(key[0], tuple)
            and len(key) == 4
            and key[2] == "cross"
        ):
            colours, adjacent, cells = key[1]
            side = key[-1]
            assert not adjacent and side not in colours and cells[side][2] > 0
        else:
            continue
        cols.add(j)
    assert sorted(cols) == sorted(s.unit_cols)
    start = len(s.pos) - 1 - 2 * len(cols)
    assert start >= 0
    for i, j in enumerate(s.unit_cols):
        assert s.pos[start + 2 * i] == {0: 1, j: -1}
        assert s.pos[start + 2 * i + 1] == {0: 1, j: 1}


def exact(s, cert):
    """Expand each factor column as its own quadratic form over all ordered pairs."""
    assert set(cert) == {"equalities", "nonnegative", "factors"}
    assert all(type(v) is list for v in cert.values())
    coeff = [0] * len(s.ids)

    def validate(row):
        for j, x in row.items():
            assert type(j) is int and 0 <= j < len(coeff) and type(x) is int

    def add(row, weight):
        for j, x in row.items():
            coeff[j] += weight * x

    for tag, rows in (("equalities", s.eq), ("nonnegative", s.pos)):
        for w, row in zip(cert[tag], rows, strict=True):
            assert type(w) is int and (tag == "equalities" or w >= 0)
            validate(row)
            if w:
                add(row, w)
    for block, factor in zip(s.blocks, cert["factors"], strict=True):
        n = len(block)
        assert type(factor) is list and len(factor) == n
        columns = [[] for _ in range(n)]
        for i, row in enumerate(factor):
            assert type(row) is list and len(row) == i + 1 and len(block[i]) == n
            for j, x in enumerate(row):
                assert type(x) is int
                if x:
                    columns[j].append((i, x))
            for j in range(n):
                validate(block[i][j])
                assert block[i][j] == block[j][i]
        for col in columns:
            for i, x in col:
                for j, y in col:
                    add(block[i][j], x * y)
    error = 10 * sum(map(abs, coeff[1:]))
    assert coeff[0] + error < 0
    return coeff[0], error


def unique_object(items):
    assert len(dict(items)) == len(items)
    return dict(items)


def check(name):
    s = build_model(name)
    check_domains(s, name)
    check_families(s)
    check_hypothesis(s, name)
    check_units(s, name)
    path = Path(__file__).with_name(f"joint_{name}.json.gz")
    with gzip.open(path, "rt", encoding="utf-8") as f:
        c, err = exact(s, json.load(f, object_pairs_hook=unique_object))
    print(name, len(s.ids), len(s.blocks), c, "+", err, "=", c + err, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this independent check")
    for case in CASES:
        check(case)
        gc.collect()
