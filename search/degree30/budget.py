"""One-context low-row frequencies matched to averaged pair moments.

Call apply(s) after the two-root equations have been built. All auxiliary
variables have key[0] == 'budget' and absolute value at most one.
"""

from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import gcd

from model import Form, total

# Each mark is one of HIGH, isolated pair, path edge, singleton.
HIGH = (0, 0)
MARKS = tuple(product(range(3), repeat=2))[1:]
LEAVES = (((0, 3),), ((3, 0),))
STATUS = (0, 2, 2, 1)


def permitted(rows):
    """rows is a multiset of nonzero two-sided low marks, with no leaf."""
    triples, paths = [], []
    for side in (0, 1):
        m = sum(r[side] != 0 for r in rows)
        k = sum(r[side] == 2 for r in rows)
        if m > 3 or k not in (0, 2):
            return False
        triples.append(m == 3 and k == 2)
        paths.append(k == 2)
    for a in (0, 1):
        if triples[a] and paths[1 - a]:
            if not any(r[a] and r[1 - a] == 2 for r in rows):
                return False
    return not (all(triples) and len(rows) > 4)


def patterns():
    """Unlabelled row marks in an ordered context, not incidence graphs."""
    for size in range(6):
        for rows in combinations_with_replacement(MARKS, size):
            if permitted(rows):
                yield rows
    yield from LEAVES


def status(mark):
    return tuple(STATUS[x] for x in mark)


def ordered(rows):
    """Canonical pattern name under interchange of the other two contexts."""
    return tuple(sorted(x[::-1] for x in rows))


def variable(s, rows, mark=()):
    # Uniform naming makes reflected frequencies and deficit moments equal.
    label = min((rows, mark), (ordered(rows), mark[::-1]))
    return s.var("budget", *label)


def inequalities(rows, q, d):
    """d[v] = frequency times mean deficit at ONE row of mark v."""
    yield q
    for v, u in d.items():
        yield 41 * q - 44 * u  # p >= 1/132
        if v == HIGH:
            yield u
        elif 3 in v:
            yield 25 * u - 16 * q
        elif all(v):
            yield 6 * u - q  # the sector bound on (2,2)
        else:
            yield 15 * u - q
    # Note 46 applies to any selection I and one outside row z.
    # Average inside each mark, including when z shares a mark with I.
    for a in (0, 1):
        marked = [i for i, v in enumerate(rows) if v[a] in (1, 2)]
        if len(marked) == 3:
            yield 200 * total(d[rows[i]] for i in marked) - 57 * q  # note 40
        for m in (2, 3):
            for subset in combinations(marked, m):
                cost = total(d[rows[i]] for i in subset)
                outside = {HIGH} | {r for i, r in enumerate(rows) if i not in subset}
                for z in sorted(outside):
                    if m == 3:
                        yield 50 * (cost + d[z]) - 19 * q
                    else:
                        yield 4 * (cost + 2 * d[z]) - q
                        if all(rows[i][a] == 2 for i in subset):
                            yield 25 * (cost + 3 * d[z]) - 9 * q


def pair_label(v, w):
    """Both degree-two rows share a column iff both belong to the path."""
    shared = tuple(int(i == j == 2) for i, j in zip(v, w))
    return status(v), status(w), shared


def profile_label(p):
    def degrees(i):
        return tuple(v if v <= 2 else 0 for v in p.degree(i))

    a, b = degrees(0), degrees(1)
    shared = tuple(p.counts[i + 1][2] if a[i] == b[i] == 2 else 0 for i in (0, 1))
    return a, b, shared


def variance(s, templates, mixed):
    """Aggregate group variance and its projection onto the state.

    mixed[a,b] sums <Pi_1 f_i,Pi_2 f_j> for ordered distinct roots in
    two status classes, in the pair model's 10-times-unconditional units.
    """
    # All unions of the four nonsingleton statuses. A singleton pattern
    # can also be treated by taking just the nonleaf rows in that context.
    groups = (HIGH, (2, 0), (0, 2), (2, 2))
    for k in range(1, len(groups) + 1):
        for group in combinations(groups, k):
            if (0, 2) in group and (2, 0) not in group:
                continue  # reflected copy
            upper, lower = Form(), Form()
            for counts, q, d in templates:
                m = sum(n for v, n in counts.items() if status(v) in group)
                u = total(n * d[v] for v, n in counts.items() if status(v) in group)
                # m = |S|, t = sum 9p. 8[P_S,Q_S] <= (m-1)t
                # and 8[P_S,Q_S] >= t^2-t, tangent at t=9m/10.
                upper.add(m * q - u, m - 1)
                lower.add(m * q - u, 10 * (18 * m - 10)).add(q, -81 * m * m)
            # 8 * 90 ordered roots * 9/10 for bracket rescaling.
            h = 648 * total(mixed[a, b] for a, b in product(group, repeat=2))
            s.pos.extend([upper - h, 100 * h - lower])


def primitive(forms):
    """Discard zero and repeated positive multiples; preserve signs."""
    seen = set()
    for f in forms:
        x = tuple(sorted((i, k) for i, k in f.items() if k))
        if not x:
            continue
        div = gcd(*(k for _, k in x))
        key = tuple((i, k // div) for i, k in x)
        if key not in seen:
            seen.add(key)
            yield Form(key)


def apply(s, *, groups=True):
    """Add the profile budget to a built ten-event model. Returns None."""
    first_eq, first_pos = len(s.eq), len(s.pos)
    templates = []
    counts_by_pair = defaultdict(Form)
    deficit_by_pair = defaultdict(Form)
    for rows in patterns():
        counts = Counter(rows)
        counts[HIGH] = 10 - len(rows)
        q = variable(s, rows)
        d = {v: variable(s, rows, v) for v in counts}
        templates.append((counts, q, d))
        s.eq.append(total(n * d[v] for v, n in counts.items()) - q)
        s.pos.extend(inequalities(rows, q, d))
        for v, w in product(counts, repeat=2):
            mult = counts[v] * (counts[w] - int(v == w))
            if mult:
                key = pair_label(v, w)
                counts_by_pair[key].add(q, mult)
                deficit_by_pair[key].add(d[v], mult)
    s.eq.append(total(q for _, q, _ in templates) - s.one)
    # At least one of the three contexts contains a low row. At most one
    # of the three contains a singleton. Uniform naming retains both facts.
    s.pos.extend(
        [2 * s.one - 3 * variable(s, ()), s.one - 3 * total(variable(s, rows) for rows in LEAVES)]
    )

    mixed = defaultdict(Form)
    for p in s.rows(0):
        key = profile_label(p)
        counts_by_pair[key].add(p.r, -90)
        deficit_by_pair[key].add(p.r, -90).add(p.g[1][1], 81)
        if groups:
            mixed[key[:2]].add(p.inner(p.proj(0, 1), p.proj(1, 2)))
    s.eq.extend(counts_by_pair.values())
    s.eq.extend(deficit_by_pair.values())
    if groups:
        variance(s, templates, mixed)
    s.eq[first_eq:] = primitive(s.eq[first_eq:])
    s.pos[first_pos:] = primitive(s.pos[first_pos:])


def cost(s, errors):
    """Bound |residual| for budget variables before any rescaling."""
    weights = defaultdict(lambda: [0, 0])
    for key, i in s.ids.items():
        if key[0] == "budget":
            _, rows, mark = key
            w = weights[rows]
            kind = int(bool(mark))
            w[kind] = max(w[kind], abs(errors.get(i, 0)))
    # Per canonical class, sum of distinct mean-deficit variables <= q.
    # The canonical frequencies sum to at most one.
    return max(map(sum, weights.values()), default=0)
