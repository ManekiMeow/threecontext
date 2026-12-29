"""Mass cost of a K(2,5) between two tens."""

import gzip
import json
from pathlib import Path

from unequal import Bank, Form, total
from verify import residual

FILE = Path(__file__).with_suffix(".json.gz")


def partition(rows, left, right, order=None):
    # rows lists singleton roots then the remainder. The other sizes use mask order.
    # None allows an arbitrary size, including zero.
    k = len(rows) - 1
    if order is None:
        order = tuple(range(1 << k))
    if sorted(order) != list(range(1 << k)) or len(left) != len(order) or len(right) != len(order):
        raise ValueError("mask order")
    n = list(rows) + list(left) + list(right)
    colors = [0] * len(rows) + [1] * len(left) + [2] * len(right)
    masks = [1 << i for i in range(k)] + [0] + list(order) + list(order)
    cols = range(3)
    groups = [g for g in range(len(n)) if n[g] != 0]
    G = [[g for g in groups if colors[g] == i] for i in cols]

    def adj(g, t):
        g, t = sorted((g, t))
        if colors[g] == colors[t]:
            return False
        if g < k:
            return bool(masks[g] & masks[t])
        return g == k or not (masks[g] & masks[t])

    N = {i: [j for j in groups if adj(i, j)] for i in groups}
    s = Bank((10, 10, 11))
    r = s.one
    z = Form()
    p = {i: s.var("p", i) for i in groups}
    for i in groups:
        if n[i]:
            s.pos.extend([p[i], n[i] * r - 9 * p[i]])
    for g in G:
        s.eq.append(total(p[i] for i in g) - r)
    nodes = [(g, g) for g in groups] + [(g, t) for g in groups for t in N[g]]

    def coordinate(x, y):
        return s.var("g", *sorted((x, y)))

    def gram(x, y):
        i, g = x
        j, t = y
        if g != t and not adj(g, t):
            return z
        if x == y and i == g:
            return p[i]
        if i == j and g != i and t != i and g != t and n[i] == 1:
            return z
        if g == t:
            if i == g and j != g:
                return gram((i, i), (j, j))
            if j == g and i != g:
                return gram((i, i), (j, j))
        return coordinate(x, y)

    M = [[gram(x, y) for x in nodes] for y in nodes]
    s.blocks.append(M)
    for x in nodes:
        i, g = x
        for b in groups:
            if g != b and adj(g, b):
                s.eq.append(gram(x, (b, g)) - gram(x, (b, b)))
        for c in cols:
            if c != colors[g]:
                s.eq.append(gram(x, (g, g)) - total(gram(x, (b, g)) for b in G[c] if b in N[g]))
    for i in groups:
        if n[i] is None or n[i] == 1:
            continue
        tr = {g: s.var("r", i, g) for g in N[i]}
        q = [i] + N[i]

        def rem(g, t, i=i, tr=tr):
            a = (
                n[i] * p[i]
                if g == t == i
                else tr[t]
                if g == i or g == t
                else tr[g]
                if t == i
                else z
            )
            return a - gram((i, g), (i, t))

        s.blocks.append([[rem(g, t) for g in q] for t in q])
    for g in G:
        for mask in range(1, 1 << len(g)):
            U = [x for i, x in enumerate(g) if mask & (1 << i)]
            if len(U) < 2 or any(n[i] is None for i in U):
                continue
            h, t = [c for c in cols if c != colors[g[0]]]
            X = [(i, j) for i in U for j in N[i] if colors[j] == h]
            Y = [(i, j) for i in U for j in N[i] if colors[j] == t]
            s.pos.append(
                (sum(n[i] for i in U) - 1) * total(p[i] for i in U)
                - 8 * total(gram(i, j) for i in X for j in Y)
            )
    s.dedup()
    return s


def problem(counts):
    s = partition((1, 1, 8), (5, *counts), (None,) * 4, order=(3, 1, 2, 0))
    s.pos.append(711 * (s.var("p", 0) + s.var("p", 1)) - 109 * s.one)
    return s


def cases():
    for a in range(5):
        for b in range(min(a, 5 - a) + 1):
            yield (a, b), problem((a, b, 5 - a - b))


def check(s, cert):
    c, r = residual(s, cert)
    if c + 10 * sum(map(abs, r.values())) >= 0:
        raise ValueError("bad residual")


def generate():
    from generate import round_dual, solve

    for _, s in cases():
        cert = round_dual(s, solve(s))
        check(s, cert)
        yield cert


if __name__ == "__main__":
    with gzip.open(FILE) as f:
        for (name, s), cert in zip(cases(), json.load(f), strict=True):
            check(s, cert)
            print("verified", name)
