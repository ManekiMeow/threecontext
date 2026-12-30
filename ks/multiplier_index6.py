"""Verify the finite list and the exclusions for index six.

Pass the output of the C++ local checker. With no arguments this script
instead checks the local certificates using slower standard Python.
"""

from itertools import permutations
import json
import sys
from multiplier_census import decode, signature, local_check
import lzma
from pathlib import Path

from multiplier_catalog import census, graph
import multiplier_cycles
import multiplier_extended
import multiplier_triples
import multiplier_weighted

ROOT = Path(__file__).parent
DATA = ROOT / "index6"


def groups(path):
    name = None
    with lzma.open(path, "rt") if path.suffix == ".xz" else path.open() as f:
        for line in f:
            if line.startswith("e6"):
                if name is not None:
                    yield name, rows
                name, rows = line.strip(), []
            else:
                rows.append([int(x) for x in line.split()])
    if name is not None:
        yield name, rows


def check_k4_free(data):
    """Translations fix the first label at zero. Scale the second modulo H."""
    p = data["p"]
    H = {pow(t, 6, p) for t in range(1, p)}
    S = {k: set(v) for k, v in data["sets"].items()}
    left = S["01"].copy()
    while left:
        b = min(left)
        orbit = {t * b % p for t in H}
        assert orbit <= left
        left -= orbit
        C = {c for c in S["02"] if (c - b) % p in S["12"]}
        D = {d for d in S["03"] if (d - b) % p in S["13"]}
        assert all((d - c) % p not in S["23"] for c in C for d in D)


def check_sixth_powers(name, p):
    data = graph(name)
    H = {pow(a, 6, p) for a in range(1, p)}
    assert data["p"] == p and all(set(s) == H for s in data["sets"].values())


def reduce_list():
    def read_rows(path):
        rows = [tuple(map(int, line.split())) for line in path.read_text().splitlines()]
        assert len(rows) == len(set(rows))
        return set(rows)

    remaining = read_rows(DATA / "census.txt")
    assert len(remaining) == 6770
    fast = len(sys.argv) > 1
    with lzma.open(DATA / "local.txt.xz", "rt") as f:
        for line in f:
            values = list(map(int, line.split()))
            row = tuple(values[:9])
            remaining.remove(row)
            if not fast:
                local_check(row, values[9:])
    assert len(remaining) == 180
    if fast:
        assert len(sys.argv) == 2 and remaining == read_rows(Path(sys.argv[1]))
    # Even allowing extra zeros, each of the 21 supports reduces to
    # an empty transition or a graph already ruled out by the local test.
    isolated = {row for row in remaining if any(m & 64 for m in row[3:])}
    assert len(isolated) == 21
    local_rows = read_rows(DATA / "census.txt") - remaining
    reduced = 0
    for row in isolated:
        S = decode(row)
        e, p, g = row[:3]
        assert p == 277 and 0 in S[2, 3]
        for i in (0, 1):
            assert S[i, 2] & S[3, 2] == S[i, 3] & S[2, 3] == {0}
            for j in (2, 3):
                S[i, j].remove(0)
                S[j, i].remove(0)
        # Intersect with differences reachable through each third part.
        for i, j, k in permutations(range(4), 3):
            S[i, j] &= {(x + y) % p for x in S[i, k] for y in S[k, j]}
        if not all(S.values()):
            continue
        data = dict(p=p, e=e, sets={f"{i}{j}": s for (i, j), s in S.items() if i < j})
        assert signature(data) in local_rows
        reduced += 1
    assert reduced == 6
    print("6590 local certificates and 21 isolated triangles", flush=True)
    return remaining - isolated


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    singles, unions = set(census(6, "s")), set(census(6, "u"))
    assert (len(singles), len(unions)) == (76, 35)
    new = set(census(6, "n"))
    assert len(new) == 48
    remaining = reduce_list()
    names = singles | unions | new
    assert len(remaining) == len(names) and remaining == {signature(graph(k)) for k in names}
    checked = []
    for name, rows in groups(DATA / "additional_cycles.txt.xz"):
        multiplier_cycles.verify(name, rows[0], rows[1:])
        checked.append(name)
    for name, rows in groups(DATA / "triples.txt"):
        multiplier_triples.verify(graph(name), rows)
        checked.append(name)
    for name, rows in groups(DATA / "cycles.txt.xz"):
        multiplier_cycles.verify(name, rows[0], rows[1:])
        checked.append(name)
    for name, rows in groups(DATA / "extended.txt.xz"):
        check_k4_free(graph(name))
        multiplier_extended.verify(name, rows[0], rows[1], rows[2:])
        checked.append(name)
    # A subgraph in allowed-overlap convention inherits the obstruction.
    smaller, larger = "e6u32_p601", "e6u31_p601"
    assert larger in checked and graph(smaller)["p"] == graph(larger)["p"]
    for k, S in graph(smaller)["sets"].items():
        assert set(S) <= set(graph(larger)["sets"][k])
    checked.append(smaller)
    name = "e6s67_p1153"
    args = json.loads((ROOT / "multiplier_weighted.json").read_text())
    assert args[1] == 6
    check_sixth_powers(name, args[0])
    multiplier_weighted.verify(*args)
    checked.append(name)
    import multiplier_fifth

    for name, p in [("e6s70_p1801", 1801), ("e6s71_p1933", 1933)]:
        check_sixth_powers(name, p)
        multiplier_fifth.main(p)
        checked.append(name)
    import multiplier_klein

    name = "e6s52_p601"
    multiplier_klein.verify(name)
    checked.append(name)
    excluded = set(checked)
    assert len(excluded) == len(checked) and excluded <= names
    assert unions | new <= excluded
    print(
        f"Excluded {len(excluded & singles)}/{len(singles)} logged singles, all "
        f"{len(unions)} logged unions and all {len(new)} additional patterns."
    )
    print("Unresolved", sorted(names - excluded))
    for k in sorted(names - excluded):
        print(*signature(graph(k)))


if __name__ == "__main__":
    main()
