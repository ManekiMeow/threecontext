"""Restrict one event's degree into a ten using only probability floors.

No maximality, symmetry, or assumption on unmarked C probabilities.
"""

import gzip
import json
from fractions import Fraction as Q
from pathlib import Path

from unequal import Bank, Form, total
from verify import residual

FILE = Path(__file__).with_name("five.json.gz")
# Mask order 1,2,12 (two marks), then 3,13,23,123.
# An omitted cell vanishes. All other cell coordinates may be zero.
# (c weight, marked weights, omitted A masks, extra A cell weights,
#  uncovered A mass weight, strict upper bound times N).
RULES = [
    (15, (12, 12), (), {3: 1}, 2, 4710),
    (1, (3, 3, 3), (), {7: 1}, 1, 1610),
    (3, (4, 4, 4), (4,), {7: 1}, 1, 2000),
    (11, (12, 9, 9), (2, 4, 7), {1: 1, 6: 2}, 3, 5860),
    (8, (6, 6, 9), (1, 2, 4, 7), {5: 2, 6: 2}, 3, 5000),
]
N = 1000


def check_degree():
    # Assume L >= .097, 3w+7L >= .942, 11w+50L >= 5.86 and L <= .1.
    l = Q(97, N)
    w = (Q(942, N) - 7 * Q(1, 10)) / 3
    x, y = 5 * l, 4 * l
    z = 1 - x - y
    if not (
        11 * l > 1
        and 0 < z < y <= x
        and w * (1 / x + 1 / y + 1 / z) > 1
        and w > Q(1, 25)
        and 1836 * l > 175
        and w + 16 * l >= Q(1610, N)
        and Q(942, N) + 11 * l >= 2
        and 8 * Q(5860, N) + 84 * l >= 55
    ):
        raise ValueError("floors do not suffice")


def model(rule):
    weight, beta, omitted, extra, penalty, target = rule
    k = len(beta)
    s = Bank((10, 10, 11))
    r = s.one
    z = k + 1
    w = s.var("z")
    u = [s.var("b", i) for i in range(k)]
    score = weight * w + total(t * v for t, v in zip(beta, u, strict=True))
    g = [[10 * r] + u + [w]]
    for i in range(k):
        g.append([u[i]] + [u[i] if i == j else Form() for j in range(k)] + [s.var("bz", i)])
    g.append([w] + [s.var("bz", i) for i in range(k)] + [w])
    s.eq.append(w - total(g[i + 1][z] for i in range(k)))
    groups = {}
    for side in range(2):
        for m in range(1, 1 << k):
            if side == 0 and m in omitted:
                continue
            j = len(g)
            v = s.var("mass", j)
            if side == 0 and m in extra:
                score = score + extra[m] * v
            row = [v] + [s.var("e", j, i) if m & (1 << i) else Form() for i in range(k)] + [Form()]
            for (p, t), h in groups.items():
                row.append(s.var("e", j, h) if side != p and not m & t else Form())
            for i, x in enumerate(row):
                g[i].append(x)
            g.append(row + [v])
            groups[side, m] = j
        for i in range(1, k + 1):
            s.eq.append(
                u[i - 1]
                - total(g[i][h] for (p, t), h in groups.items() if p == side)
                - side * g[i][z]
            )
        if side == 0:
            score = score + penalty * (10 * r - total(g[0][j] for j in groups.values()))
            s.pos.append(N * score - 10 * target * r)
    s.blocks = [g]
    return s


def check(s, cert):
    c, r = residual(s, cert)
    if c + 10 * sum(map(abs, r.values())) >= 0:
        raise ValueError("failed separation")


def generate():
    from generate import round_dual, solve

    for rule in RULES:
        s = model(rule)
        cert = round_dual(s, solve(s))
        check(s, cert)
        yield cert


if __name__ == "__main__":
    check_degree()
    with gzip.open(FILE) as f:
        for rule, cert in zip(RULES, json.load(f), strict=True):
            s = model(rule)
            check(s, cert)
            print("verified", rule, "order", len(s.blocks[0]))
