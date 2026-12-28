"""One-sided cubic support forces every opposite degree into {2,3,4}."""

import gzip
import json
import sys
from pathlib import Path

from tt_29 import problem
from tt_30 import certificate, check, cycles

FILE = Path(__file__).with_suffix(".json.gz")
C = {3: 10}
PROFILES = [
    {2: 3, 3: 6, 6: 1},
    {1: 1, 3: 8, 5: 1},
    {1: 1, 3: 7, 4: 2},
    {2: 3, 3: 5, 4: 1, 5: 1},
    {2: 2, 3: 7, 5: 1},
]


def base(j):
    s = problem([C, PROFILES[j]])
    for side in range(2):
        row = s.pos["lower", side]
        row[0] = -[0, 0, 3, 3, 6 - side][j]
        for n in s.eq["total", side]:
            if n:
                for m, k in s.eq["paths", n].items():
                    if m != n:
                        row[m] = k * (k - 1) // 2
    return s


def histograms():
    for g, h in ((0, 0), (0, 1), (1, 0)):
        for t in range(5 - 2 * g - 2 * h):
            a = 4 - 2 * g - 2 * h - t
            b = 5 - h - t
            c = 10 - g - h - t - a - b
            yield {
                (2, 2, 3): g,
                (2, 2, 5): h,
                (2, 3, 5): t,
                (2, 3, 3): a,
                (3, 3, 5): b,
                (3, 3, 3): c,
            }


def roots(s):
    # Recover the names of root and column variables from the singleton
    # contraction rows. The allocation of a column is (u,z,energy).
    owner, opp = {}, {}
    for k, row in s.pos.items():
        if k[0] == "single":
            for j, c in row.items():
                if c == 1:
                    owner[j] = k[1]
                elif c == -1:
                    opp[j - 2] = k[1]
                else:
                    raise ValueError("singleton")
    return owner, opp


def profiles(s, H, b5=None):
    owner, opp = roots(s)
    for n, (side, d, t) in owner.items():
        if side == 0:
            s.pos["hc", t][n] = -1
            s.pos["hc", t][0] = H[t]
        else:
            if b5 and d == 5 and -s.eq["wall", n][n] != b5 - 1:
                s.eq["kill", n][n] = 1
            for L, m in H.items():
                s.eq["hh", n, L][n] = -m
            for u in s.eq["colcount", n, 3]:
                if u != n:
                    s.eq["hh", n, opp[u][2]][u] = 1


def shared(s, n):
    # X is cubic, so every pair contributing a four-cycle has a
    # two-element shared degree multiset.
    for m in s.eq["paths", n, 5]:
        if m == n:
            continue
        S = tuple(j for j in (2, 3, 5) for _ in range(s.eq["paths", n, j][m]))
        if len(S) == 2:
            yield m, S


def corners(s, H, k, I=None):
    owner, _ = roots(s)
    C2 = None
    if I:
        C2 = (2, 3) if (2, 2, 3) in I else (3, 3)
    for n, (side, d, t) in owner.items():
        if side:
            continue
        for m, S in shared(s, n):
            if S == (3, 5):
                f = ("highpair", 2 in t)
                s.pos[f][0] = k if 2 in t else 2 - k
                s.pos[f][m] = -1
            elif 5 in S or C2 and S != C2:
                s.eq["zeroc", m][m] = 1
    if not I:
        return
    for n, (side, d, t) in owner.items():
        if side:
            continue
        for m, S in shared(s, n):
            if S == C2:
                s.pos["othpair", t][0] = I.count(t)
                s.pos["othpair", t][m] = -1
    for n, (side, d, t) in owner.items():
        if side:
            continue
        for target, incident in [((3, 5), [(2, 3, 5), (3, 3, 5)]), (C2, I)]:
            f = ("rest", t, target)
            s.pos[f][0] = H[t] - incident.count(t)
            s.pos[f][n] = -1
            for m, S in shared(s, n):
                if S == target:
                    s.pos[f][m] = 1


def cases():
    for j in range(len(PROFILES)):
        yield f"base{j}", base(j)
    for j in (2, 3):
        for r in (0, 1, 2):
            yield f"{j}r{r}", cycles([C, PROFILES[j]], r)
    order = [C, PROFILES[-1]]
    yield "r1", cycles(order, 1)
    for r in (2, 3, 4):
        for k, H in enumerate(histograms()):
            s = cycles(order, r)
            profiles(s, H, 2 if (r, k) == (2, 10) else None)
            yield f"r{r}h{k}", s
    H = list(histograms())[-1]
    for k in (0, 2):
        s = cycles(order, 2)
        profiles(s, H, 1)
        corners(s, H, k)
        yield f"k{k}", s
    for i, I in enumerate([[(2, 2, 3), (2, 3, 5)], [(3, 3, 3), (3, 3, 5)], [(3, 3, 3)] * 2]):
        s = cycles(order, 2)
        profiles(s, H, 1)
        corners(s, H, 1, I)
        yield f"k1i{i}", s


def run(create=False):
    data = {} if create else json.loads(gzip.decompress(FILE.read_bytes()))
    seen = set()
    for key, s in cases():
        if key in seen:
            raise ValueError("duplicate label")
        seen.add(key)
        if create:
            data[key] = certificate(s)
            print(key, s.size, flush=True)
        check(s, data[key])
    if set(data) != seen:
        raise ValueError("coverage")
    print(len(seen), "reflected-flow certificates verified")
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    run("--generate" in sys.argv)
