"""Independently recover the populations and contacts of SIX_ROLES.md."""

import gzip
import json
from collections import Counter
from itertools import (
    chain,
    combinations,
    combinations_with_replacement,
    permutations,
    product,
)

import six_roles as family
from audit_across import conditions
from audit_five import expand, unique

U = range(5)


def inds(mask):
    return {i for i in range(mask.bit_length()) if mask & (1 << i)}


def bits(col):
    return sum(1 << i for i in col)


def rows(seq):
    return [set(U) - inds(m) for m in seq]


def label(Y):
    """Canonical hit columns of Y x U for unlabeled rows and columns."""
    return min(
        tuple(sorted(bits(i for i, row in enumerate(L) if b in row) for b in U))
        for L in permutations(Y)
    )


def patterns(k):
    """Generate columns of Y x U. Use only the conclusions of SIX_INTO_ELEVEN."""
    for cols in combinations_with_replacement(range(1, 1 << k), 5):
        Y = [{b for b, m in enumerate(cols) if i in inds(m)} for i in range(k)]
        if any(len(L) not in (3, 4) for L in Y) or len(set(map(frozenset, Y))) < k:
            continue
        if sum(a < b for a, b in permutations(Y, 2)) > 1:
            continue
        if k == 4:
            if sum(len(L) == 3 for L in Y) < 2 or set.intersection(*Y):
                continue
            if any(a < b for a, b in permutations(Y, 2)):
                continue
        if cols == label(Y):
            yield cols


def actions(Y):
    """Order rows first, then match the fibers of each U-column label."""
    k = len(Y)
    typ = [bits(i for i, L in enumerate(Y) if b in L) for b in U]
    by_type = {t: [j for j in U if typ[j] == t] for t in sorted(set(typ))}
    for r in permutations(range(k)):
        rho = [bits(r[i] for i in inds(m)) for m in range(1 << k)]
        if sorted(rho[t] for t in typ) != sorted(typ):
            continue
        for match in product(*(permutations(by_type[rho[t]]) for t in by_type)):
            p = dict(
                zip(chain.from_iterable(by_type.values()), chain.from_iterable(match))
            )
            yield tuple(rho), tuple(bits(p[j] for j in inds(m)) for m in range(32))


def domains(Y):
    """Maximum possible U-list H of an A event of Y-label q.

    A row i missing from q must hit H. If so, H itself works and every
    admissible list is a subset of H. Record all hitting subsets.
    """
    for q in range(1 << len(Y)):
        H = set(U).difference(*(Y[i] for i in inds(q)))
        need = [L for i, L in enumerate(Y) if i not in inds(q)]
        if any(H.isdisjoint(L) for L in need):
            continue
        hits = {
            bits(J)
            for size in range(len(H) + 1)
            for J in combinations(H, size)
            if all(not L.isdisjoint(J) for L in need)
        }
        assert bits(H) in hits
        yield q, (H, hits)


def counts_of_ten(k, labels):
    """Distribute ten among column types. The all-ones class includes the root."""
    full = (1 << k) - 1
    order = sorted(labels, reverse=True)
    assert order[0] == full and order[-1] == 0
    chosen = {}

    def visit(i, left, totals):
        q = order[i]
        if q == 0:
            if min(totals) >= 3 and totals.count(6) <= 1:
                yield chosen | ({0: left} if left else {})
            return
        I = inds(q)
        hi = min(left, 6 - max(totals[j] for j in I))
        for n in range(int(q == full), hi + 1):
            if n:
                chosen[q] = n
            yield from visit(
                i + 1, left - n, [v + n * (j in I) for j, v in enumerate(totals)]
            )
            chosen.pop(q, None)

    yield from visit(0, 10, [0] * k)


def compatible(Y, counts):
    """Read off A lists of Y; test the two orientations of K3,4 and the exchange rule."""
    ten = [inds(q) for q, n in counts.items() for _ in range(n)]
    A = [{a for a, col in enumerate(ten) if i in col} for i in range(len(Y))]
    for i, j in permutations(range(len(Y)), 2):
        if (Y[i] <= Y[j]) != (A[j] <= A[i]):
            return False
    if len(set.intersection(*A)) >= 3 and len(Y) == 4:
        return False
    for triple in combinations(range(len(Y)), 3):
        L = [A[i] for i in triple]
        common = set.intersection(*L)
        if len(common) >= 4:
            return False
        # If all three common A events include a degree-three root, Y is strictly heavier.
        if len(Y) == len(common) == 3 and (
            max(map(len, L)) <= 4 or any(not (a - b - c) for a, b, c in permutations(L))
        ):
            return False
        R = [Y[i] for i in triple]
        exchanges = all(
            len(a - b) == 1 for side in (L, R) for a, b in permutations(side, 2)
        )
        if exchanges and any(
            len(set.union(*side) - set.intersection(*side)) != 3
            or any(len(a - set.intersection(*side)) != 1 for a in side)
            for side in (L, R)
        ):
            return False
    return True


def options(Y, counts, table):
    """A direct (noniterative) test of all lower-bound witnesses.

    For a fixed column b, the maximum lists H are jointly attainable for
    these lower bounds. A particular event is forced to contain b if omitting
    it alone fails a lower bound. The last condition only checks pairwise
    distinguishability, not simultaneous realizability.
    """
    possible = {}
    for q in counts:
        H, candidates = table[q]
        must = set()
        for b in H:
            eligible = {z for z in counts if b in table[z][0]}
            if sum(counts[z] for z in eligible) == 3:
                must.add(b)
            for i in inds(q):
                if sum(counts[z] for z in eligible if i in inds(z)) == 1:
                    must.add(b)
        possible[q] = frozenset(m for m in candidates if must <= inds(m))
        assert bits(H) in possible[q]
    for b in U:
        eligible = {q for q in counts if b in table[q][0]}
        if sum(counts[q] for q in eligible) < 3:
            return
        covered = set().union(*(inds(q) for q in eligible))
        if any(b not in L and i not in covered for i, L in enumerate(Y)):
            return
    all_hits = set().union(*possible.values())
    if not all(
        any(len(inds(m) & {b, c}) == 1 for m in all_hits) for b, c in combinations(U, 2)
    ):
        return
    return possible


def candidates(Y):
    table = dict(domains(Y))
    for counts in counts_of_ten(len(Y), table):
        if compatible(Y, counts):
            opt = options(Y, counts, table)
            if opt is not None:
                yield counts, opt


def grouped(Y, counts, opt, sym):
    """Label groups and recover contacts independently of family.model."""
    k = len(Y)
    full = (1 << k) - 1
    T = {("y", i): 1 for i in range(k)} | {"rest": 10 - k}
    A = {"x": 1}
    for q in sorted(counts, reverse=True):
        n = counts[q] - (q == full)
        if n:
            A["a", q] = n
    B = {("b", b): 1 for b in U} | {"W": 6}
    sizes = T | A | B
    edges = {}

    def put(a, b, v):
        edges[a, b] = edges[b, a] = v

    for side in T, A, B:
        for i, j in product(side, repeat=2):
            put(i, j, 0)
    for i, L in enumerate(Y):
        y = ("y", i)
        put(y, "x", 1)
        put(y, "W", 0)
        for b in U:
            put(y, ("b", b), int(b in L))
        for a in A:
            if a != "x":
                put(y, a, int(i in inds(a[1])))
    put("x", "rest", 0)
    put("x", "W", 1)
    for b in U:
        put("x", ("b", b), 0)
        for a in A:
            if a != "x":
                contacts = {int(b in inds(m)) for m in opt[a[1]]}
                if len(contacts) == 1:
                    put(a, ("b", b), contacts.pop())
    matrix = [[edges.get((a, b)) for b in sizes] for a in sizes]
    group = set()
    for r, p in sym:
        if {r[q]: n for q, n in counts.items()} != counts:
            continue
        image = {("y", i): ("y", r[1 << i].bit_length() - 1) for i in range(k)}
        image |= {("b", b): ("b", p[1 << b].bit_length() - 1) for b in U}
        image |= {("a", q): ("a", r[q]) for q in counts}
        group.add(tuple(list(sizes).index(image.get(a, a)) for a in sizes))
    return list(sizes.values()), matrix, group


def contacts(seq, counts):
    Y = rows(seq)
    assert sum(counts.values()) == 10 and counts[(1 << len(Y)) - 1] > 0
    d = [sum(n for q, n in counts.items() if i in inds(q)) for i in range(len(Y))]
    assert min(d) >= 3 and max(d) <= 6 and d.count(6) <= 1
    assert compatible(Y, counts)
    opt = options(Y, counts, dict(domains(Y)))
    assert opt
    return grouped(Y, counts, opt, [])[:2]


class Capture:
    """Bypass all SDP assembly when checking group labels alone."""

    def __init__(self, sizes, classes, rel, autos):
        self.data = (
            sizes,
            [[rel(i, j) for j in range(len(sizes))] for i in range(len(sizes))],
            set(map(tuple, autos)),
        )
        assert len(autos) == len(self.data[2])
        assert [sum(sizes[i] for i in C) for C in classes] == [10, 10, 11]
        assert [i for C in classes for i in C] == list(range(len(sizes)))


def key(counts):
    return tuple(sorted(counts.items()))


def check(family):
    for k, target in [(3, 10), (4, 6)]:
        expected = set(patterns(k))
        seqs = family.groups(k)
        assert len(expected) == len(seqs) == target
        assert {label(rows(s)) for s in seqs} == expected
        totals = Counter()
        for seq in seqs:
            Y = rows(seq)
            sym = list(actions(Y))
            unreduced = {key(c): o for c, o in candidates(Y)}
            seen = set()
            stats = Counter()
            for counts, choices in family.populations(seq):
                opt = {q: frozenset(ms) for q, ms in choices.items()}
                assert key(counts) not in seen
                assert opt == unreduced[key(counts)], (seq, counts)
                data = grouped(Y, counts, opt, sym)
                assert data == Capture(*family.layout(seq, counts, choices)).data, (
                    seq,
                    counts,
                )
                orbit = set()
                for r, p in sym:
                    mapped = key({r[q]: n for q, n in counts.items()})
                    moved = {r[q]: frozenset(p[m] for m in opt[q]) for q in counts}
                    assert moved == unreduced[mapped], (seq, counts, mapped)
                    orbit.add(mapped)
                assert not orbit & seen
                assert len(orbit) * len(data[2]) == len(sym)
                seen |= orbit
                stats["orbits"] += 1
                stats["labelled"] += len(orbit)
                stats["actions"] += len(sym)
                stats["groups"] += len(data[2])
                for q in counts:
                    for b in U:
                        vals = {int(b in inds(m)) for m in opt[q]}
                        if len(vals) == 1:
                            stats["forced" + str(vals.pop())] += 1
                        else:
                            stats["free"] += 1
            assert seen == set(unreduced), (seq, len(seen), len(unreduced))
            totals += stats
            print(seq, dict(stats))
        print(k, "total", dict(totals))


def main():
    from verify import residual

    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(family)
    with gzip.open(family.FILE, "rt") as f:
        data = json.load(f, object_pairs_hook=unique)
    expected = Counter()
    for seq in family.groups(3):
        for counts, _ in family.populations(seq):
            ten = [inds(s) for s, n in counts.items() for _ in range(n)]
            if any(sum(i in a for a in ten) == 6 for i in range(3)):
                assert family.key(seq, counts) in data
                expected[seq] += 1
    assert expected == {(1, 3, 12): 3, (3, 5, 24): 2}
    assert set(family.groups(4)) <= set(family.PROVED)
    assert {(1, 2, 4), (1, 2, 5), (1, 3, 6)} <= set(family.PROVED)
    values = []
    inspected = 0
    for name, seq, counts, choices in family.cases():
        z = family.model(seq, counts, choices)
        inspected += conditions(z, *contacts(seq, counts), order=(10, 10, 11))
        cert = data.pop(name)
        row = expand(z, cert)
        c, v = residual(z, cert)
        assert row == [c] + [v.get(i, 0) for i in range(1, len(row))], name
        values.append(c + 10 * sum(map(abs, row[1:])))
        assert values[-1] < 0, name
    assert not data
    print(
        len(values),
        "certificates,",
        inspected,
        "column pairs, largest upper bound",
        max(values),
    )


if __name__ == "__main__":
    main()
