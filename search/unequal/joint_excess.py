"""Fix one of nine excess-count pairs after joint_min_three. See CHECKPOINT31.md."""

from joint_population import rows
from unequal import total

PAIRS = tuple((e, f) for e in range(5) for f in range(e + 1) if e + f <= 4)


def apply(s, e, f):
    if s.context_sizes != (10, 10, 11) or (e, f) not in PAIRS:
        raise ValueError("Requires a valid 31-event excess pair")
    if any(min(p.degree()) < 3 for v in s.views.values() for p in v.rows(0)):
        raise ValueError("Requires minimum degree three")
    gram, centre = rows(s)
    labels = sorted({i for i, j in centre})
    marks = [None] + [(i, b) for i in labels for b in (0, 1)]
    for threshold, number in ((6, e), (7, f)):
        group = [(i, 0) for i in labels if max(i[1]) >= threshold]
        for mark in marks:
            s.eq.append(total(gram[mark, k] for k in group) - number * gram[mark, None])
    # At least one event reaches five by the three-or-four exclusion.
    s.pos.append(total(gram[None, (i, 0)] for i in labels if max(i[1]) >= 5) - s.one)


if __name__ == "__main__":
    import joint
    from joint_cert import count, A, C

    if not __debug__:
        raise RuntimeError("Enable assertions")
    s = joint.problem(A, 3, 11)
    assert len(PAIRS) == 9
    for e, f in PAIRS:
        n = len(s.eq)
        apply(s, e, f)
        h = (len(s.eq) - n) // 2
        for threshold, number, idx in ((6, e, n), (7, f, n + h), (5, 1, None)):
            x = (
                2 * count(s, A, lambda d: max(d) >= threshold)
                + count(s, C, lambda d: max(d) >= threshold)
                - number * s.one
            )
            row = s.pos[-1] if idx is None else s.eq[idx]
            assert not any((row - x).values())
        print((e, f), 2 * h, "equations and one inequality")
        del s.eq[n:]
        s.pos.pop()
