"""The four columns missed by a six with three companions. See SIX_FOUR_POSITIONS.md."""

import argparse
import gzip
import json
from pathlib import Path

from three_by_four import check, system


FILE = Path(__file__).with_suffix(".json.gz")

# Each digit names a member of E. Each string gives L_i for one indexed column.
# The shorter tests mark only three columns, including all unindexed columns.
SHORT = {
    2: (("01",), ("012",), ("0123",)),
    3: (("012", "012"),),
}
EXCLUDED = {
    2: (
        ("02", "02"),
        ("02", "03"),
        ("02", "13"),
        ("02", "023"),
        ("023", "023"),
        ("023", "123"),
    ),
    3: (
        ("01", "01", "01"),
        ("01", "01", "02"),
        ("01", "01", "012"),
        ("01", "02", "012"),
    ),
}
REMAINING = {
    2: (("02", "12"), ("02", "23"), ("02", "123"), ("23", "23"), ("23", "023")),
    3: (("01", "02", "12"),),
}


def key(ell, lists):
    return "-".join((str(ell), *lists))


def matrices(ell, lists):
    # Number A by E, then the d_i, then the four rows of S. Use the
    # unindexed columns of V first, followed by the marked v_i.
    e = 6 - ell
    rows = [{0, 1, 2}]
    if ell == 2:
        rows.append({0, 1, 3})
    for i, labels in enumerate(lists):
        rows.append(set(map(int, labels)) | {e + i})
    marks = len(rows)
    counts = [0] * (1 << marks)
    for a in range(10):
        mask = sum(1 << i for i, row in enumerate(rows) if a in row)
        counts[mask] += 1
    size, eq, pos = system(counts, marks=marks)

    # Each nonempty mask cell has its vector after the marked triples.
    # Its deficit is at most 3/20 for a positive mask and at least 17/20
    # for the zero mask, which contains S.
    slot = 1 + 3 * marks
    for mask, m in enumerate(counts):
        if not m:
            continue
        w = [0] * size
        if mask:
            w[0], w[slot] = 3 - 20 * m, 180
        else:
            w[0], w[slot] = 20 * m - 17, -180
        pos.append(
            [
                x * (j == 0) + y * (i == 0)
                for i, x in enumerate(w)
                for j, y in enumerate(w)
            ]
        )
        slot += 3
    return size, eq, pos


def run(ell=2):
    data = json.loads(gzip.decompress(FILE.read_bytes()))
    expected = {key(ell, lists): lists for lists in SHORT[ell] + EXCLUDED[ell]}
    found = {name for name in data if name.startswith(f"{ell}-")}
    if len(expected) != {2: 9, 3: 5}[ell] or found != set(expected):
        raise ValueError("certificate inventory does not match the table")
    for name, lists in expected.items():
        check(*matrices(ell, lists), data[name])
    print("ell", ell, len(expected), "certificates checked")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ell", type=int, choices=(2, 3), default=2)
    run(parser.parse_args().ell)
