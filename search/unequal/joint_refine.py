"""Refine the partner columns of second-projection Grams by ordered degrees."""

from collections import defaultdict
from unequal import Form
from twice import arrow, root


def label(p, dest, mode):
    deg = p.degree(1)
    if mode == "side":
        deg = tuple(max(2, min(k, 4)) for k in deg)
    elif mode == "flags":
        deg = tuple(k <= 2 for k in deg)
    elif mode != "full":
        raise ValueError(mode)
    if dest:
        return bool(p.edges), p.counts[2][2], deg
    return tuple(n[2] for n in p.counts[1:]), deg


def marks(p, dest):
    if not dest:
        lead = [[1], p.neighbours(1), p.neighbours(2), p.proj(0, 1), p.proj(0, 2)]
        for col in lead:
            yield p.inner(col, [2])
        for j in (1, 2, 3, 4):
            yield p.inner(lead[j], p.proj(1, 1 + j % 2))
    else:
        u = p.inner([2], p.neighbours(2))
        y = p.inner([2], p.proj(0, 2))
        yield from (
            p.g[1][2],
            p.inner([2], p.neighbours(1)),
            u,
            p.g[1][2],
            y,
            p.inner(p.neighbours(1), p.proj(1, 2)),
            u,
            y,
        )
    yield p.g[2][2]


def apply(s, mode="full"):
    old = len(s.ids)
    identify(s)
    for o, v in s.views.items():
        a, b, c = o
        exchanged = s.views[a, c, b]
        for d in sorted({p.degree() for p in v.rows(0)}):
            if (o, d) > ((a, c, b), d[::-1]):
                continue
            root(v, d, exchanged)
            blocks = v.blocks[-3:]
            del v.blocks[-3:]
            for dest, block in enumerate(blocks):
                if dest == 2 and b == c and d == d[::-1]:
                    continue
                view = exchanged if dest == 2 else v
                size = o[dest] - int(not dest)
                n = 8 if dest else 9
                columns = defaultdict(lambda n=n: [Form() for _ in range(n + 1)])
                for p in view.rows(int(bool(dest)), d[::-1] if dest == 2 else d):
                    values = columns[label(p, dest, mode)]
                    for row, term in zip(values, marks(p, dest), strict=True):
                        row.add(term, size)
                top = [row[:n] for row in block[:n]]
                arrow(s, top, columns.values())
    if old != len(s.ids):
        raise ValueError("Missing second-projection variables")


def identify(s):
    """Identify both copies of a second projection after B,C exchange."""
    for name in s.ids:
        if name[1] != "twice":
            continue
        (a, b, c), _, d, ij = name
        other = ((a, c, b), "twice", d[::-1], tuple(sorted(1 + ((k - 1) ^ 1) for k in ij)))
        if other not in s.ids:
            raise ValueError(f"Missing exchanged projection {name}")
        if name < other:
            s.eq.append(s.var(*name) - s.var(*other))
