"""Small grouped projection test for distant partners in a ten."""

import gzip
import json
from pathlib import Path

from unequal import Bank, Form
from verify import residual

FILE = Path(__file__).with_suffix(".json.gz")


def problem(h):
    """Bank is used for integer forms only. The other context sizes are free."""
    s = Bank((10, 10, 11))
    r = s.one
    z = Form()
    names = ["psi", "x", "U", "S", "T", "Bx", "Cx", "BU", "CU", "AS", "CS", "AT", "BT"]
    gram = [[s.var(*sorted((i, j))) for i in range(len(names))] for j in range(len(names))]
    s.blocks = [gram]

    def g(i, j):
        return gram[i][j]

    s.eq.append(g(0, 0) - r)
    for i in range(1, 5):
        s.eq.append(g(i, i) - g(0, i))
    groups = [[0, 1, 2, 9, 11], [0, 3, 5, 7, 12], [0, 4, 6, 8, 10]]
    for a, b, d in [
        (1, 5, 1),
        (1, 6, 2),
        (2, 7, 1),
        (2, 8, 2),
        (3, 9, 0),
        (3, 10, 2),
        (4, 11, 0),
        (4, 12, 1),
    ]:
        for t in groups[d]:
            s.eq.append(g(a, t) - g(b, t))
    for i, j in [(1, 2), (2, 3), (2, 4), (1, 3), (1, 4)]:
        s.eq.append(g(i, j) - (g(1, 1) if i == 1 and j > 2 else z))
    for i, j in [
        (3, 4),
        (3, 6),
        (4, 5),
        (5, 6),
        (5, 7),
        (6, 8),
        (5, 12),
        (6, 10),
        (9, 2),
        (11, 2),
    ]:
        s.eq.append(g(i, j))
    # Probability caps and group bounds in A.
    for i, t in [(1, 1), (2, h)]:
        s.pos.extend([g(i, i), t * r - 9 * g(i, i)])
    s.pos.append((9 - h) * r - 9 * (r - g(1, 1) - g(2, 2)))
    s.pos.append((h - 1) * g(2, 2) - 8 * g(7, 8))
    s.pos.append(
        (8 - h) * (r - g(1, 1) - g(2, 2))
        - 8 * (r - 2 * g(1, 1) - 2 * g(2, 2) + g(7, 8) + g(5, 8) + g(6, 7))
    )
    return s


def cases():
    for h, bound in [(1, 77), (2, 62), (3, 47), (4, 35), (5, 23)]:
        s = problem(h)
        s.pos.append(100 * s.blocks[0][3][3] - bound * s.one)
        yield ("mass", h, bound), s
    s = problem(5)
    g = s.blocks[0]
    for i, j, t, m in [(3, 9, 10, 7), (4, 11, 12, 8)]:
        s.pos.append(m * s.one - 9 * (s.one - g[i][i]))
        s.pos.append((m - 1) * (s.one - g[i][i]) - 8 * (s.one - 2 * g[i][i] + g[j][t]))
    yield ("five", 7, 8), s
    for h in range(1, 6):
        s = problem(h)
        # Complement of S in B has h+2 members. No other B or C counts used.
        g = s.blocks[0]
        s.pos.append((h + 2) * s.one - 9 * (s.one - g[3][3]))
        s.pos.append((h + 1) * (s.one - g[3][3]) - 8 * (s.one - 2 * g[3][3] + g[9][10]))
        d = 18 if h <= 3 else 30
        s.pos.append(d * g[1][1] - s.one)
        yield ("tight", h, d), s


def check(s, cert):
    c, r = residual(s, cert)
    if c + sum(map(abs, r.values())) >= 0:
        raise ValueError("no strict separation")


def generate():
    from generate import round_dual, solve

    for name, s in cases():
        cert = round_dual(s, solve(s))
        check(s, cert)
        yield cert


if __name__ == "__main__":
    with gzip.open(FILE) as f:
        for (name, s), cert in zip(cases(), json.load(f), strict=True):
            check(s, cert)
            print("verified", name)
