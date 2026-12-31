"""Sparse changes of basis for the three largest tests. See JOINT_SECTORS.md."""

from collections import defaultdict

import joint_endpoint as endpoint
import joint_hub as hub
import joint_same as same
import joint_selected as selected
from unequal import Form


def basis(labels, mode):
    """For each column give its transformed coordinates in the label basis."""
    if mode not in ("hub", "end", "match"):
        raise ValueError(mode)
    groups = defaultdict(list)
    for i, (r, d, j) in enumerate(labels):
        if mode == "hub":
            if r > 2:
                d = d[:1]
            if r and not any(d) and j in (0, 1, 4, 5):
                continue
        groups[r, d, j].append(i)
    for u, I in groups.items():
        r, d, j = u
        sector = 0
        row = Form((i, 1) for i in I)

        def minus(col, side=r, d=d, row=row):
            for i, (t, h, k) in enumerate(labels):
                if t == side and k == col and h[: len(d)] == d:
                    row.add({i: 1}, -1)

        if mode == "hub":
            # Split off the ray of the center.
            if not r:
                if j == 1:
                    sector = 1
                else:
                    minus(1)
            elif r <= 2:
                if j in (4, 5):
                    sector = 1
                elif j < 3:
                    minus(5 if j == 1 else 4)
            else:
                if j == 4:
                    sector = 1
                elif j == 3:
                    sector = -1
                elif j == 0:
                    minus(4)
                else:
                    minus(5 if j == 1 else 4, r - 2)
        elif mode == "match":
            # Matched positions and remaining positions.
            if j >= 5:
                sector = 1
            elif j == 3:
                sector = -1
            elif j == 1:
                minus(4)
            else:
                minus({0: 7, 2: 5, 4: 6}[j])
                sector = 2
        elif mode == "end":
            # The two endpoint rays are orthogonal.
            if r < 3:
                if j:
                    sector = r
                else:
                    minus(1)
                    sector = -1
            elif j >= 6:
                sector = 1 + (j % 2)
            else:
                minus([6, 8, 6, 7, 8, 9][j])
                if j < 2:
                    minus(7 + j * 2)
        yield u, sector, row


def flip(mode, u):
    r, d, j = u
    if mode == "hub":
        if r == 0:
            return r, d[::-1], j ^ 1 if j >= 2 else j
        return (3 - r if r < 3 else 7 - r), d, j
    if mode == "match":
        return 1 - r, d, j
    if r < 3:
        return 3 - r, d, j
    return r, d[::-1], j ^ 1 if j >= 2 else j


def dot(M, x, y):
    out = Form()
    for i, h in x.items():
        for j, k in y.items():
            out.add(M[i][j], h * k)
    return Form((i, v) for i, v in out.items() if v)


def change(syst, o, mode, labels, B):
    """Keep both symmetry components and require every dropped entry to vanish."""
    data = list(basis(labels, mode))
    swap = o[0] == o[2] if mode == "match" else o[1] == o[2]
    index = {u: k for k, (u, s, t) in enumerate(data)}
    plus, minus = [], []
    for k, (u, s, t) in enumerate(data):
        j = index[flip(mode, u)] if swap else k
        if j == k:
            plus.append((s, t))
        if k < j:
            v, h, w = data[j]
            if flip(mode, v) != u:
                raise ValueError("Not an involution")
            g = s if h == s else 3
            plus.append((g, t + w))
            minus.append((g, t - w))
    if minus:
        syst.eq.extend(dot(B, v, w) for _, v in plus for _, w in minus)
    for lst in [plus, minus]:
        if not lst:
            continue
        lst = sorted(lst, key=lambda x: x[0])
        M = [[dot(B, x, y) for _, y in lst] for _, x in lst]
        for i, (h, _) in enumerate(lst):
            for j, (k, _) in enumerate(lst[:i]):
                if h >= 0 and k >= 0 and h != k:
                    syst.eq.append(M[i][j])
                    M[i][j] = M[j][i] = Form()
        yield M


def apply(s):
    def group(d):
        return d[0] >= 4, d[1] >= 4

    s.eq.extend(row for _, row in endpoint.balances(s))
    for o in sorted(s.views):
        if o[1] <= o[2]:
            labels, B = endpoint.build(s, o, group)
            s.blocks.extend(change(s, o, "end", labels, B))
    same.apply(s, threshold=6)
    for o in sorted(s.views):
        if o[0] <= o[2]:
            labels, B = selected.build(s, o, 2, group)
            s.blocks.extend(change(s, o, "match", labels, B))
    for o in sorted(s.views):
        if o[1] <= o[2]:
            labels, B = hub.build(s, o, group)
            s.eq.extend(row for _, row in hub.relations(labels, B))
            s.blocks.extend(change(s, o, "hub", labels, B))
