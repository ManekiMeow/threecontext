"""Direct ray-by-ray control for the center basis of JOINT_SECTORS.md."""

from collections import Counter, defaultdict
from itertools import permutations
from math import lcm
from types import SimpleNamespace

import control
import joint_sectors
import review_joint
from unequal import Form


def exchange(key):
    side, d, slot = key
    if not side:
        return side, d[::-1], slot ^ int(slot in (2, 3))
    return (3 if side <= 2 else 7) - side, d, slot


def reduced(sub):
    side, flags, slot = sub
    if side >= 3:
        flags = flags[:1]
    if not side or any(flags) or slot in (2, 3):
        return side, flags, slot
    return None


def reference_plan(labels):
    """Output key -> (sector, coefficients in the raw hub.build labels)."""
    groups = defaultdict(list)
    index = {v: i for i, v in enumerate(labels)}
    for j, k in enumerate(labels):
        reduced_key = reduced(k)
        if reduced_key is not None:
            groups[reduced_key].append(j)
    out = {}
    for key, group in groups.items():
        side, _, slot = key
        v = {i: 1 for i in group}
        profile = (1, 1, 1, 1) if side == 0 else (4, 5, 4, None, 4, 5)
        if side > 2 and slot == 3:
            out[key] = (-1, v)
            continue
        if slot == profile[slot]:
            out[key] = (1, v)
            continue
        if profile[slot] is not None:
            for i in group:
                r, d, j = labels[i]
                target = r - 2 if r > 2 and j in (1, 2) else r
                h = index.get((target, d, profile[slot]))
                if h is not None:
                    v[h] = -1
        out[key] = (0, v)
    return out


def check_symbolic(labels, module):
    """Compare strictly on the raw basis. No canceling using equations."""
    ref = reference_plan(labels)
    observed = {
        u: (s, {k: h for k, h in row.items() if h})
        for u, s, row in module.basis(labels, "hub")
    }
    assert ref == observed, [
        (u, ref.get(u), observed.get(u))
        for u in set(ref) | set(observed)
        if ref.get(u) != observed.get(u)
    ][:3]
    assert list(ref) == list(observed)
    return ref


def labels_for(orders, N):
    out = set()
    for A, B, C in orders:
        for x in A:
            for j in range(4):
                out.add((0, (len(B & N[x]), len(C & N[x])), j))
        for side, D, E in [(1, B, C), (2, C, B)]:
            for y in D:
                flags = (len(A & N[y]) >= 4, len(E & N[y]) >= 4)
                for j in range(5):
                    out.add((side + 2, flags, j))
                if A & N[y]:
                    for j in range(6):
                        out.add((side, flags, j))
    return sorted(out)


def columns(A, B, C, N, x, G, den):
    """Uncompressed columns from separate labels, using Gaussian integer coefficients."""
    m = G[x][x][0]
    q = den // m
    cols = defaultdict(dict)

    def put(key, terms):
        dst = cols[key]
        for j, r, s in terms:
            a, b = dst.get(j, (0, 0))
            if r + a or s + b:
                dst[j] = (r + a, s + b)
            else:
                dst.pop(j, None)

    def F(items):
        return [(i, den, 0) for i in items]

    a, b = B & N[x], C & N[x]
    psi = F([len(G) - 1])
    ray = F([x])
    for slot, terms in enumerate((psi, ray, F(a), F(b))):
        put((0, (len(a), len(b)), slot), terms)
    for side, D, E in [(1, B, C), (2, C, B)]:
        for y in D:
            U, V = A & N[y], E & N[y]
            flags = len(U) >= 4, len(V) >= 4
            r, s = G[x][y]
            values = [psi, F([y]), F(U), F(V), ray, [(x, q * r, q * s)]]
            for j, entries in enumerate(values):
                if x in U:
                    put((side, flags, j), entries)
                if j < 5:
                    put((side + 2, flags, j), entries)
    return cols


def act(row, v):
    """Product of a Gaussian integer row and a sparse column."""
    r, s = 0, 0
    for i, (a, b) in v.items():
        u, t = row[i]
        r += u * a - t * b
        s += u * b + t * a
    return r, s


def lincomb(terms):
    scaled = defaultdict(lambda: [0, 0])
    for weight, v in terms:
        for i, (a, b) in v.items():
            scaled[i][0] += weight * a
            scaled[i][1] += weight * b
    return {i: (a, b) for i, (a, b) in scaled.items() if a or b}


def direct_projection(G, x, v):
    r, s = act(G[x], v)
    m = G[x][x][0]
    assert r % m == s % m == 0
    return {x: (r // m, s // m)} if r or s else {}


def gram_add(H, G, cols):
    products = [[act(row, v) for row in G] for v in cols]
    for i, v in enumerate(cols):
        if not v:
            continue
        for j in range(i + 1):
            if not cols[j]:
                continue
            row = products[j]
            term = 10 * sum(a * row[k][0] + b * row[k][1] for k, (a, b) in v.items())
            H[i][j] += term
            if i != j:
                H[j][i] += term


def weighted(matrix, u, v):
    return sum(a * b * matrix[i][j] for i, a in u.items() for j, b in v.items())


def cases():
    for fixture in (control.h33, control.asymmetric_h33, control.refined_h33):
        sizes, matrix = fixture()
        data = control.Data(sizes, matrix)
        yield data.C, data.E, [[(v, 0) for v in row] for row in data.G], True
    yield review_joint.contexts, review_joint.N, review_joint.G, False


def projected_split(o, keys, target, sectors):
    """Use physical exchange only when the two side sizes agree."""
    loc = {v: i for i, v in enumerate(keys)}
    sym = [loc[exchange(v)] if o[1] == o[2] else i for i, v in enumerate(keys)]
    assert all(
        sym[sym[i]] == i and sectors[i] == sectors[sym[i]] for i in range(len(keys))
    )
    assert all(
        target[i][j] == target[k][l]
        for i, k in enumerate(sym)
        for j, l in enumerate(sym)
    )
    plus, minus = [], []
    for i, j in enumerate(sym):
        if i == j:
            plus.append((sectors[i], {i: 1}))
        elif i < j:
            plus.append((sectors[i], {i: 1, j: 1}))
            minus.append((sectors[i], {i: 1, j: -1}))
    assert all(not weighted(target, u, v) for _, u in plus for _, v in minus)
    for spec in (plus, minus):
        if spec:
            cols = sorted(spec, key=lambda pair: pair[0])
            yield [[weighted(target, u, v) for _, v in cols] for _, u in cols]


def samples(module):
    for contexts, N, G, physical in cases():
        den = lcm(*(G[x][x][0] for x in range(len(G) - 1)))
        groups = defaultdict(list)
        for perm in permutations(map(set, contexts)):
            groups[tuple(map(len, perm))].append(perm)
        for o, orders in groups.items():
            labels = labels_for(orders, N)
            raw = [[0] * len(labels) for _ in labels]
            ref = (
                reference_plan(labels) if not module else check_symbolic(labels, module)
            )
            keys = list(ref)
            sectors, changes = zip(*ref.values())
            n = len(keys)
            target = [[0] * n for _ in keys]
            prior = [[0] * n for _ in keys]
            for A, B, C in orders:
                for x in A:
                    orig = columns(A, B, C, N, x, G, den)
                    vectors = [orig[k] for k in labels]
                    vals = []
                    compact = []
                    for i, (kind, change) in enumerate(ref.values()):
                        v = lincomb(
                            (1, vectors[j])
                            for j, k in enumerate(labels)
                            if reduced(k) == keys[i]
                        )
                        compact.append(v)
                        proj = direct_projection(G, x, v)
                        projected = lincomb((w, vectors[j]) for j, w in change.items())
                        if kind == 1:
                            assert projected == proj == v
                        elif kind == 0:
                            assert projected == lincomb(((1, v), (-1, proj))), (
                                o,
                                x,
                                keys[i],
                                projected,
                                proj,
                            )
                        else:
                            assert kind == -1 and projected == v
                        vals.append(projected)
                    gram_add(raw, G, vectors)
                    gram_add(prior, G, compact)
                    gram_add(target, G, vals)
            assert all(
                target[i][j] == weighted(raw, changes[i], changes[j])
                for i in range(n)
                for j in range(n)
            )
            assert all(
                not target[i][j]
                for i in range(n)
                if sectors[i] == 1
                for j in range(n)
                if sectors[j] == 0
            )
            blocks = list(projected_split(o, keys, target, sectors))
            if physical:
                assert (
                    sum(control.psd_rank(B) for B in blocks)
                    == control.psd_rank(target)
                    == control.psd_rank(prior)
                )
            if module:
                M = [[Form({0: t}) if t else Form() for t in line] for line in raw]
                s = SimpleNamespace(eq=[])
                test = list(module.change(s, o, "hub", labels, M))
                assert all(not any(r.values()) for r in s.eq)
                print(len(s.eq), "orthogonality equations", end=", ")
                assert len(test) == len(blocks)
                for matrix, expected in zip(test, blocks, strict=True):
                    observed = [[v.get(0, 0) for v in row] for row in matrix]
                    assert observed == expected, (o, len(observed), len(expected))
            yield o, keys, blocks, sectors, physical, len(orders)


def inventory(module):
    """Check all actual centers and classes admitted by the current list pool."""
    import joint_catalog
    import six_profiles

    degrees = defaultdict(set)
    rows = six_profiles.current()
    for p in rows:
        for o, d in joint_catalog.marks(p):
            degrees[o].add(d)
    for o, ds in sorted(degrees.items()):
        if o[1] > o[2]:
            continue
        keys = {(0, d, j) for d in ds for j in range(4)}
        for side in (1, 2):
            for d in degrees[o[side], o[0], o[3 - side]]:
                h = tuple(z >= 4 for z in d)
                keys.update((side, h, j) for j in range(6))
                keys.update((side + 2, h, j) for j in range(5))
        ref = check_symbolic(sorted(keys), module)
        if o[1] == o[2]:
            assert set(map(exchange, ref)) == set(ref)
        print(
            len(rows), o, len(keys), len(ref), dict(Counter(s for s, _ in ref.values()))
        )


def test(module=None):
    if module:
        inventory(module)
    centers = entries = checks = posted = 0
    for o, keys, blocks, sectors, physical, count in samples(module):
        centers += o[0] * count
        entries += len(keys) ** 2
        checks += int(physical) * len(blocks)
        posted += sum(len(M) ** 2 for M in blocks)
        print(
            o,
            len(keys),
            dict(Counter(sectors)),
            list(map(len, blocks)),
            "PSD" if physical else "formal",
        )
    print(
        centers,
        "centers,",
        entries,
        "entries,",
        posted,
        "post-split entries,",
        checks,
        "physical PSD checks",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    test(joint_sectors)
