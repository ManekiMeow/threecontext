"""Restrict one event's degree into a ten using only probability floors.

No maximality, symmetry, or assumption on unmarked C probabilities.
"""

import gzip
import json
from pathlib import Path
from fractions import Fraction as Q

from unequal import Bank, Form, total
from verify import residual

FILE = Path(__file__).with_name("nofive.json.gz")
# Mask order 1,2,12 (two marks), then 3,13,23,123.
# An omitted cell vanishes. All other cell coordinates may be zero.
# (c weight, marked weights, omitted A masks, extra A cell weights,
#  uncovered A mass weight, strict upper bound times N).
RULES = [
    (5, (3, 3), (), {}, 1, 15350),
    (3, (10, 10, 10), (), {7: 2}, 3, 49250),
    (6, (7, 3, 3), (2, 4, 7), {}, 1, 23200),
    (2, (3, 3, 3), (3, 4, 7), {}, 1, 15500),
    (11, (15, 15, 31), (4, 7), {1: 4, 2: 4, 3: 3}, 7, 115920),
    (1, (3, 9, 9), (6, 7), {1: 1}, 2, 32500),
]
L = 991
R = 900
N = 10000


def check_degree():
    # k >= 4 implies positive sector masses x>=5L/N, y>=4L/N.
    # Their third sector is at most 1 - 9L/N and is the smallest.
    x, y = Q(5 * L, N), Q(4 * L, N)
    z = 1 - x - y
    if not (
        11 * L > N
        and 0 < z < y <= x
        and Q(R, N) * (1 / x + 1 / y + 1 / z) > 1
        and Q(R, N) > Q(1, 25)
    ):
        raise ValueError("sector or leaf case")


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
    from generate import solve, round_dual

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
            weight, beta, omitted, extra, h, target = rule
            margin = weight * R + (sum(beta) + sum(extra.values()) + 5 * h) * L - target
            if margin < 0:
                raise ValueError("floors do not suffice")
            print("verified", beta, "order", len(s.blocks[0]), "margin times N", margin)
