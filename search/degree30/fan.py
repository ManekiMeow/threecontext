"""Three-context contractions on weighted classes, with exact neighbourhood identities."""

from collections import defaultdict

from model import Form, total


def equations(s):
    """Condition on the first degree pair, and interchange a neighbourhood sum
    with a degree-weighted sum. Assumes 10 events in each context.
    """
    for d in sorted({p.degree() for p in s.rows(0)}):
        same = list(s.rows(0, d))
        cross = list(s.rows(1, d))
        reverse = list(s.rows(1, d[::-1]))

        def neighbours(p, a):
            idx = [3 + j for j, (c, m) in enumerate(p.cells) if c == a and m & 2]
            if p.edges and a == 0:
                idx.append(1)
            return idx

        def dot(p, k, idx):
            lead = [p.neighbours(1), p.neighbours(2), p.proj(0, 2)][k]
            return p.inner(lead, idx)

        def tot(rows, k, q):
            return total(p.degree(1)[q] * dot(p, k, [2]) for p in rows)

        # Z=N_C(i) or P_C f_i. Sum <Z,N_B(j)> over j in A,
        # and <Z,N_A(y)> over y in B. Diagonal of first sum is zero.
        for k in (1, 2):
            yield 9 * total(dot(p, k, neighbours(p, 1)) for p in same) - 10 * tot(cross, k, 0)
        # Z=N_B(i), N_C(i), P_C f_i. Sum <Z,N_A(y)> over y in B.
        for k in (0, 1, 2):
            diag = total(dot(p, k, [1]) for p in same)
            yield (
                10 * total(dot(p, k, neighbours(p, 0)) for p in cross)
                - 9 * tot(same, k, 0)
                - d[0] * diag
            )
        # Z=N_B(i), sum <Z,N_C(y)> and <Z,P_C f_y> over y in B.
        yield total(dot(p, 0, neighbours(p, 2)) for p in cross) - tot(reverse, 1, 1)
        yield total(10 * dot(p, 0, p.proj(1, 2)) - dot(p, 0, [0]) for p in cross)


def part(d):
    # Reversing the ordered degrees swaps 1 and 2, fixes 0,3,4.
    if min(d) <= 2:
        return 0 if max(d) <= 2 else 1 if d[0] <= 2 else 2
    return 3 if d == (3, 3) else 4


def kernel(s):
    """Unscaled real Gram, with profile inner products originally scaled by 10.
    Entries combine same-event, distinct same-context and cross-root profiles.
    """
    g = defaultdict(Form)

    def labels(p, order, root):
        # order maps profile colour to actual colour A=0, B=1, C=2.
        a = p.colours[root]
        f = order[a]
        d = p.degree(root)
        if [b for i, b in enumerate(order) if i != a] != sorted(set(order) - {f}):
            d = d[::-1]
        h = part(d)
        out = [((f, h, "X"), [root + 1]), ((f, h, "S"), [0])]
        if f == 2:
            return out
        for b in (1 - f, 2):
            colour = order.index(b)
            idx = [3 + j for j, (c, m) in enumerate(p.cells) if c == colour and m & (1 << root)]
            if p.edges and colour == p.colours[1 - root]:
                idx.append(2 - root)
            out.append(((f, h, "C" if b == 2 else "N"), idx))
        # Against a vector in C, P_C f_i can be replaced by f_i.
        c = order.index(2)
        out.append(((f, h, "P"), [root + 1] if c in p.colours else p.proj(root, c)))
        return out

    def accumulate(p, left, right, factor):
        for i, x in left:
            for j, y in right:
                if i <= j:
                    g[i, j].add(p.inner(x, y), factor)

    for f in range(3):
        for r in range(f, 3):
            order = (f, r, 3 - f - r) if f != r else (f, *sorted({0, 1, 2} - {f}))
            for p in s.rows(int(f != r)):
                first = labels(p, order, 0)
                second = labels(p, order, 1)
                accumulate(p, first, second, 9 + int(f != r))
                if f == r:
                    accumulate(p, first, first, 1)
    return g


def labels(sign):
    # Test the signed sum of the A,B vectors. For C use eigenvectors
    # of the involution reversing the ordered degrees.
    for h in range(5):
        for a in "XNCSP" if h != 4 else "XNC":
            yield [(1, (0, h, a)), (sign, (1, h, a))]
    for a in "XS":
        yield [(1, (2, 1, a)), (sign, (2, 2, a))]
        if sign == 1:
            for h in (0, 3):
                yield [(1, (2, h, a))]


def blocks(s):
    g = kernel(s)
    for sign in (-1, 1):
        pool = list(labels(sign))

        def dot(a, b):
            return total((u * v) * g[tuple(sorted((l, r)))] for u, l in a for v, r in b)

        yield [[dot(a, b) for b in pool] for a in pool]


def apply(s, gram=True):
    if s.context_sizes != (10, 10, 10) or not s.rename_contexts:
        raise ValueError("Requires symmetric ten-event context tables")
    s.eq.extend(equations(s))
    if gram:
        s.blocks.extend(blocks(s))
