"""Verify the strengthening to allowed K4-free multiplier supports.

Inputs are the complete output of enumerate6.cpp --templates and optionally
the remainder from localcheck.cpp after the additional local certificates.
The exclusions for actual supports are checked separately.
"""

from collections import Counter
from itertools import permutations
import lzma
from pathlib import Path
import sys
from multiplier_catalog import graph, PAIRS
from multiplier_census import signature, local_check
from multiplier_cycles import verify
from multiplier_index6 import groups

ROOT = Path(__file__).parent
DATA = ROOT / "index6"


def read(path):
    rows = [tuple(map(int, line.split())) for line in path.read_text().splitlines()]
    assert len(set(rows)) == len(rows) and all(len(row) == 9 for row in rows)
    return set(rows)


def check_subgraphs(rows, certificates):
    """Match each row to a certified supergraph under a relabelling."""
    if not rows:
        return
    e, p, g = next(iter(rows))[:3]
    assert all(r[:3] == (e, p, g) for r in rows | certificates)
    allowed = 1 << e
    # Bit i of covers[j][m] says the i-th graph allows every difference
    # in the mask m at pair j. Index only nonempty submasks.
    covers = [[0] * (2 * allowed) for _ in PAIRS]
    for i, row in enumerate(sorted(certificates)):
        for table, mask in zip(covers, row[3:]):
            s = mask
            while s:
                table[s] |= 1 << i
                s = (s - 1) & mask

    shift = [
        [(m & allowed) | sum(1 << ((i + k) % e) for i in range(e) if m >> i & 1) for k in range(e)]
        for m in range(2 * allowed)
    ]
    neg = (p - 1) // 2 % e
    for row in rows:
        oriented = {}
        for (i, j), m in zip(PAIRS, row[3:]):
            oriented[i, j] = shift[m]
            oriented[j, i] = shift[shift[m][neg]]
        for perm in permutations(range(4)):
            offsets = (oriented[perm[i], perm[j]] for i, j in PAIRS)
            for masks in zip(*offsets):
                matches = -1
                for table, m in zip(covers, masks):
                    matches &= table[m]
                    if not matches:
                        break
                if matches:
                    break
            else:
                continue
            break
        else:
            raise AssertionError(("uncovered", row))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if len(sys.argv) not in (2, 3):
        raise SystemExit("Pass the template census and optionally the local checker output.")
    rows = read(Path(sys.argv[1]))
    assert Counter(row[0] for row in rows) == {3: 15, 4: 154, 5: 718, 6: 54226}
    exact = read(ROOT / "multiplier_census.txt") | read(DATA / "census.txt")
    assert exact <= rows
    local = set()
    with lzma.open(DATA / "template_local.txt.xz", "rt") as f:
        for line in f:
            values = list(map(int, line.split()))
            row = tuple(values[:9])
            assert row in rows and row not in exact
            assert row not in local
            local.add(row)
            if len(sys.argv) == 2:
                local_check(row, values[9:])
    assert len(local) == 4038
    if len(sys.argv) == 3:
        assert read(Path(sys.argv[2])) == rows - local
    cycles = set()
    for name, tests in groups(DATA / "template_cycles.txt.xz"):
        assert name.startswith("e6t")
        verify(name, tests[0], tests[1:])
        cycles.add(signature(graph(name)))
    assert len(cycles) == 2 and cycles <= rows - exact - local
    known = exact | local | cycles
    # Each candidate left open by the separate index-six calculation
    # has only one bit in each mask, so it cannot dominate a different
    # canonical pattern. Omit all single-class graphs from this step.
    by_input = {}
    by_certificate = {}
    for row in rows - known:
        by_input.setdefault(row[:3], set()).add(row)
    for row in known:
        if any(m.bit_count() > 1 for m in row[3:]):
            by_certificate.setdefault(row[:3], set()).add(row)
    for key, group in sorted(by_input.items()):
        check_subgraphs(group, by_certificate[key])
    print(
        f"{len(rows)} templates, {len(exact)} previously classified, "
        f"{len(local)} local, {len(cycles)} fourth-order, {len(rows-known)} subgraphs."
    )


if __name__ == "__main__":
    main()
