"""Neighbor patterns on the opposite ten at a six into the eleven. See SIX_ROLES.md."""

import argparse
import gzip
import json
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations
from pathlib import Path

import six_into_eleven
from six_from_eleven import Cover, verify

FILE = Path(__file__).with_suffix(".json.gz")
PROVED = (
    (1, 2, 4),
    (1, 2, 5),
    (1, 3, 6),
    (1, 2, 12, 20),
    (1, 6, 10, 18),
    (1, 6, 10, 20),
    (3, 5, 6, 24),
    (3, 5, 9, 18),
    (3, 5, 10, 20),
)


def groups(k):
    if k == 4:
        return sorted(six_into_eleven.OPEN)
    return sorted(t for t in six_into_eleven.patterns(3) if 0 not in t)


def weights(seq):
    """Class in A determined by its exact contacts in U."""
    out = {}
    for mask in range(32):
        role = sum(1 << i for i, m in enumerate(seq) if mask & m == mask)
        out.setdefault(role, []).append(mask)
    return out


def perms(seq):
    for p in permutations(range(5)):
        nxt = six_into_eleven.relabel(seq, p)
        if tuple(sorted(nxt)) == seq:
            yield [seq.index(t) for t in nxt], p


def move(role, f):
    return sum(1 << f[i] for i in range(len(f)) if role >> i & 1)


def lists_ok(seq, population):
    indices = range(len(seq))
    Y = [{j for j, s in enumerate(population) if s >> i & 1} for i in indices]
    if any(not 3 <= len(x) <= 6 for x in Y) or sum(len(x) == 6 for x in Y) > 1:
        return False
    # Inclusion reverses in a maximal extension. seq lists the omissions.
    if any(
        (seq[i] & seq[j] == seq[j]) != (Y[i] >= Y[j]) for i in indices for j in indices
    ):
        return False
    for triple in combinations(indices, 3):
        i, j, l = triple
        common = len(Y[i] & Y[j] & Y[l])
        if common > 3:
            return False
        if len(seq) == 3 and common == 3:
            if min(map(len, Y)) < 4 or max(map(len, Y)) < 5:
                return False
            if any(1 << r not in population for r in indices):
                return False
        # Simultaneous one-for-one exchanges need a common core on both sides.
        exchanges = all(
            len(Y[r] - Y[t]) == 1 and (seq[r] & ~seq[t]).bit_count() == 1
            for r, t in permutations(triple, 2)
        )
        if exchanges and (
            common != len(Y[i]) - 1
            or (seq[i] | seq[j] | seq[l]).bit_count() != seq[i].bit_count() + 1
        ):
            return False
    return True


def propagate(seq, counts, options):
    """Force contacts needed for degree three and for each missing Y-U pair."""
    while True:
        state = sum(map(len, options.values()))
        if any(not arr for arr in options.values()):
            return False
        for b in range(5):
            candidates = [
                s for s, arr in options.items() if any(q >> b & 1 for q in arr)
            ]
            count = sum(counts[s] for s in candidates)
            if count < 3:
                return False
            if count == 3:
                for s in candidates:
                    options[s] = [q for q in options[s] if q >> b & 1]
            for i, m in enumerate(seq):
                if not m >> b & 1:
                    continue
                witnesses = [s for s in candidates if s >> i & 1]
                if not witnesses:
                    return False
                if sum(counts[s] for s in witnesses) == 1:
                    s = witnesses[0]
                    options[s] = [q for q in options[s] if q >> b & 1]
        if state == sum(map(len, options.values())):
            break
    # If two columns must agree on every row they could be merged.
    return all(
        any((q >> b & 1) != (q >> c & 1) for arr in options.values() for q in arr)
        for b, c in combinations(range(5), 2)
    )


def populations(seq):
    w = weights(seq)
    full = (1 << len(seq)) - 1
    roles = sorted(w, reverse=True)
    red = {tuple(roles.index(move(a, f)) for a in roles) for f, _ in perms(seq)}
    # Distribute the nine A events other than x among the available classes.
    for tup in combinations_with_replacement(roles, 9):
        population = (full, *tup)
        A = Counter(population)
        if A[full] > (3 if len(seq) == 3 else 2):
            continue
        vec = tuple(A[i] for i in roles)
        if any(tuple(vec[j] for j in p) < vec for p in red):
            continue
        if not lists_ok(seq, population):
            continue
        counts = {s: A[s] for s in roles if A[s]}
        options = {s: w[s][:] for s in counts}
        if propagate(seq, counts, options):
            yield counts, options


def layout(seq, counts, options):
    k = len(seq)
    x = k + 1
    full = (1 << k) - 1
    keys = [full] + [s for s, c in counts.items() if c - (s == full) > 0]
    b = x + len(keys)
    n = (
        [1] * k
        + [10 - k, 1]
        + [counts[s] - (s == full) for s in keys[1:]]
        + [1] * 5
        + [6]
    )
    c = [range(x), range(x, b), range(b, b + 6)]
    assert [sum(n[i] for i in a) for a in c] == [10, 10, 11]
    ctx = {i: g for g, a in enumerate(c) for i in a}

    def rel(i, j):
        i, j = sorted((i, j))
        if ctx[i] == ctx[j]:
            return 0
        if i < k:
            if j < b:
                return keys[j - x] >> i & 1
            return int(j < b + 5 and not (seq[i] >> (j - b) & 1))
        if i == k:
            return 0 if j == x else None
        if j == b + 5:
            return 1 if i == x else None
        bits = {mask >> (j - b) & 1 for mask in options[keys[i - x]]}
        return next(iter(bits)) if len(bits) == 1 else None

    autos = []
    for f, p in perms(seq):
        code = {s: move(s, f) for s in counts}
        if any(counts.get(code[s]) != counts[s] for s in counts):
            continue
        g = list(range(len(n)))
        g[:k] = f
        g[b : b + 5] = [b + i for i in p]
        for j, s in enumerate(keys[1:], 1):
            g[x + j] = x + keys.index(code[s], 1)
        assert all(rel(i, j) == rel(g[i], g[j]) for i in g for j in g)
        autos.append(g)
    return n, c, rel, autos


def model(seq, counts, options):
    z = Cover(*layout(seq, counts, options))
    z.build()
    return z


def key(seq, counts):
    return (
        ",".join(map(str, seq)) + "|" + ",".join(f"{r}={n}" for r, n in counts.items())
    )


def opposite_six(counts):
    return any(sum(n for s, n in counts.items() if s >> i & 1) == 6 for i in range(3))


def cases():
    for k in (3, 4):
        for seq in groups(k):
            for counts, options in populations(seq):
                if seq in PROVED or (k == 3 and opposite_six(counts)):
                    yield key(seq, counts), seq, counts, options


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    args = parser.parse_args()
    certs = {} if args.generate else json.loads(gzip.decompress(FILE.read_bytes()))
    seen = set()
    for name, seq, counts, options in cases():
        print(name, flush=True)
        s = model(seq, counts, options)
        if args.generate:
            import joint_solve as js

            dual = js.solve(s, {}, eps=1e-8, shift=True, reg=1e-6)
            js.polish(s, {}, dual)
            certs[name] = js.round_dual(s, dual, 10**11, target=False)
        verify(s, certs[name])
        seen.add(name)
    if set(certs) != seen:
        raise ValueError("Unexpected certificate keys")
    if args.generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
