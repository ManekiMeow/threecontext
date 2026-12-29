"""Two-edge path identities with list masses, list sums and projections."""

from unequal import total


def mark(p, tag):
    if tag == "projected":
        return p.inner(p.proj(0, 2), p.proj(0, 2))
    return total(p.g[j][j] for j in p.neighbours(tag))


def vector(p, tag):
    if tag == "PC":
        return p.proj(0, 2)
    return p.neighbours(1 if tag == "SB" else 2)


def terminal(p, side):
    return [p.cell(side, 2)] if p.counts[side][1] else []


def sides(s):
    """Yield the two evaluations of each moment in a fixed physical order."""
    for o, v in sorted(s.views.items()):
        a, b, c = o
        for d in sorted({p.degree() for p in v.rows(0)}):
            for tag in (1, 2, "projected"):
                own = [(p, mark(p, tag)) for p in v.rows(0, d)]
                cross = [(p, mark(p, tag)) for p in v.rows(1, d)]
                yield (
                    (o, d, tag, "ABA"),
                    (a - 1) * total(p.counts[1][2] * w for p, w in own),
                    b * total((p.degree(1)[0] - 1) * w for p, w in cross if p.edges),
                )
                if tag == "projected":
                    continue
                rev = [(p, mark(p, 3 - tag)) for p in s.views[a, c, b].rows(1, d[::-1])]
                yield (
                    (o, d, tag, "ABC"),
                    c * total(p.counts[2][2] * w for p, w in rev),
                    b * total(p.degree(1)[1] * w for p, w in cross if p.edges),
                )

            edges = [p for p in v.rows(1, d) if p.edges]
            for tag in ("SB", "SC", "PC"):
                yield (
                    (o, d, tag, "ABA"),
                    (a - 1)
                    * total(p.counts[1][2] * p.inner(vector(p, tag), [2]) for p in v.rows(0, d)),
                    b * total(p.inner(vector(p, tag), terminal(p, 0)) for p in edges),
                )
            yield (
                (o, d, "SB", "ABC"),
                c
                * total(
                    p.counts[2][2] * p.inner(p.neighbours(2), [2])
                    for p in s.views[a, c, b].rows(1, d[::-1])
                ),
                b * total(p.inner(p.neighbours(1), terminal(p, 2)) for p in edges),
            )


def apply(s):
    s.eq.extend(left - right for _, left, right in sides(s))
