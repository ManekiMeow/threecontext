"""Deficit paid by k events in a ten given at most t noncommon columns."""

from unequal import System, Form, total
from rowcaps import verify
from pathlib import Path
import gzip
import json

FILE = Path(__file__).with_suffix(".json.gz")

# Strict lower bounds on the sum of (1-9p_i) over k events.
LIMITS = {
    (2, 5): (14, 25),
    (2, 6): (29, 100),
    (2, 7): (1, 10),
    (2, 8): (1, 250),
    (3, 6): (3, 5),
    (3, 7): (21, 100),
    (3, 8): (1, 100),
    (4, 7): (21, 50),
    (4, 8): (1, 20),
    (5, 8): (21, 100),
    (6, 8): (11, 30),
}


def system(k, t):
    a = 10
    s = System()
    z = s.one
    H, K, V, Z = "H", "K", "V", "Z"
    B = [("B", i) for i in range(1, k)]
    C = [("C", i) for i in range(1, k + 1)]
    L = ["o", H, K, V, Z] + B + C

    def m(i):
        if i == "o":
            return z
        return s.var("p", K if i in (V, Z) else i)

    def dot(i, j):
        if L.index(i) > L.index(j):
            return dot(j, i)
        if i == "o":
            return m(j)
        if i == j:
            return m(i) if i in (H, K) else s.var("norm", i)
        if i == H:
            if j in (K, V):
                return s.var("r")
            if j == Z:
                return Form()
            return dot(j, j)
        if i == K:
            if j in (V, Z):
                return dot(j, j)
            return Form()
        if i == V or (i == Z and j in B):
            return s.var("free", i, j)
        if i in B and j in C and i[1] + j[1] <= k:
            return s.var("mix", i, j)
        return Form()

    s.blocks = [[[dot(i, j) for i in L] for j in L]]

    def sign(i, j):
        if i == H or j == H:
            n = 1 if i == j else (i if i != H else j)[1]
            return k - n
        return (k * i[1] if i == j else 0) - i[1] * j[1]

    W = [H] + B + C[:-1]
    s.blocks.append([[sign(i, j) * dot(i, j) for i in W] for j in W])
    p, q = m(H), m(K)
    s.eq.extend([p - dot(H, K) - total(m(i) for i in B), p - total(m(i) for i in C)])
    s.pos.extend(
        [
            (a - k - 9) * z + (17 - a + k) * p - 8 * total(dot(i, j) for i in B for j in C),
            (t - 9) * z + (17 - t) * q - 8 * dot(V, Z),
        ]
    )
    num, den = LIMITS[k, t]
    s.pos.append(9 * den * p - (k * den - num) * z)
    return s


def run(generate=False):
    data = [] if generate else json.loads(gzip.decompress(FILE.read_bytes()))
    if generate:
        from generate import solve, round_dual

        for k, t in LIMITS:
            s = system(k, t)
            cert = round_dual(s, solve(s))
            verify(s, cert)
            data.append(cert)
            print(k, t, "verified")
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))
    for (k, t), cert in zip(LIMITS, data, strict=True):
        verify(system(k, t), cert)
    print(len(data), "deficit bounds verified")


if __name__ == "__main__":
    import sys

    run("--generate" in sys.argv)
