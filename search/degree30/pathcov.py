"""Covariances of two state-scaled edge marks meeting at one centre.
Run after variance19. Require cap(d,enhanced) as a valid degree-specific cap.
"""

from collections import defaultdict

from d19 import cap
from model import Form, total


def label(p):
    return min(4, p[0]), min(4, p[1])


def apply(s, enhanced=True, same=True):
    # Ordered degrees at a centre i refer first to the y context and then k.
    z, t, H, B = (defaultdict(Form) for _ in range(4))
    for p in s.rows(0):
        t[p.degree()].add(p.g[1][1])
    for p in s.rows(1):
        if not p.edges:
            continue
        d = p.degree()
        z[d].add(s.energy[p.renamed(True, False).counts], 10)
        pair = tuple(sorted((d, p.degree(1))))
        u = 2 * s.var("four", "marked_energy", pair)
        a, b = cap(d, enhanced)
        s.pos.append(a * s.energy[p.renamed(True, False).counts] - b * u)
        if d <= p.degree(1):
            s.blocks.append([[p.r, p.g[1][2]], [p.g[1][2], u]])
        B[d].add(u, 10)
    for d in t:
        a, b = cap(d, enhanced)
        H[d] = 2 * s.var("d19", "half_second", min(d, d[::-1]))
        s.pos.extend([d[0] * B[d] - H[d], a * (d[0] * z[d] - t[d]) - b * (d[0] * B[d] - H[d])])
    for dest in [0, 1] if same else [1]:
        table = defaultdict(lambda: [Form() for _ in range(4)])
        for p in s.rows(dest):
            if p.edges or not p.counts[1 + dest][2]:
                continue
            j = p.cell(1 + dest, 3)
            m = p.counts[1 + dest][2]
            key = tuple(sorted(label(p.degree(i)) for i in [0, 1])), m
            left = label(p.degree()) <= label(p.degree(1))
            a, b = (1, 2) if left else (2, 1)
            for x, y in zip(table[key], [m * p.r, p.g[j][j], p.g[a][j], p.g[b][j]]):
                x.add(y, 9 + dest)
        if not dest:
            # Add the diagonal y=k; in this loop y is first and i second.
            for p in s.rows(1):
                if not p.edges:
                    continue
                key = ("diagonal", label(p.degree()), label(p.degree(1)))
                for x, y in zip(table[key], [p.r, p.g[2][2], p.g[1][2], p.g[1][2]]):
                    x.add(y, 10)
        # Real Gram of the two marks added together and the middle mass.
        R = total((d[0] * d[dest]) * H[d] for d in t)
        M = 2 * total(d[dest] * H[d] for d in t)
        A = 2 * total(d[dest] * B[d] for d in t) + 2 * total(H.values())
        L = A - 4 * total(H.values())
        for key, (r, c, x, y) in table.items():
            f, g, h = [100 * s.var("four", "pathcov", dest, key, a) for a in range(3)]
            s.blocks.append([[r, x + y, c], [x + y, f, g], [c, g, h]])
            A = A - f
            M = M - g
            R = R - h
            if not dest and key[0] != "diagonal" and key[0][0] != key[0][1]:
                j = 100 * s.var("four", "pathcov", dest, key, 3)
                s.blocks.append([[r, x - y], [x - y, j]])
                L = L - j
        s.blocks.append([[A, M], [M, R]])
        if not dest:
            s.pos.append(L)
