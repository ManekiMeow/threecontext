"""The fifth-order test on the Klein four group times a prime field.

A normalized step belongs to one cyclic orbit of order h=(p-1)/2.
Integers p*i+x encode a pair (i,x) with i in the Klein group. The
equations retain the separate resolutions of the four bases.
"""

from pathlib import Path
import sys
import numpy as np
from multiplier_catalog import graph
import multiplier_fifth as fifth


def matrices(p, data):
    assert (p - 1) % 12 == 0 and data["p"] == p and data["e"] == 6
    h = (p - 1) // 2
    g = next(t for t in range(2, p) if len({pow(t, i, p) for i in range(p - 1)}) == p - 1)
    powers = [pow(g, 2 * i, p) for i in range(h)]
    H = [(1 + i % 3) * p + a for i, a in enumerate(powers)]
    for a in range(4):
        for b in range(a + 1, 4):
            expected = {x % p for x in H if x // p == a ^ b}
            assert set(data["sets"][f"{a}{b}"]) == expected
    e = H[0]

    def sub(x, y):
        return (x - y) % p + p * ((x // p) ^ (y // p))

    def mult(i, x):
        a = x // p
        return powers[i] * x % p + (1 + (i + a - 1) % 3) * p if a else powers[i] * x % p

    assert mult(h // 2, e) == sub(0, e)
    hs = set(H)
    log = {t: i for i, t in enumerate(H)}
    assert len(hs) == h and {sub(0, x) for x in H} == hs

    def canonical(word):
        # Record step exponents relative to a first step. Reversal
        # adds h/2 to every exponent, which cancels on subtraction.
        steps = [log[sub(b, a)] for a, b in zip(word, word[1:] + word[:1])]
        return min(
            tuple((v - k) % h for v in (u[j + 1 :] + u[:j]))
            for u in (steps, steps[::-1])
            for j, k in enumerate(u)
        )

    names = {}

    def index(*w):
        return names.setdefault(canonical(w), len(names))

    unused = set(range(1, 4 * p))
    common = {}
    blocks = {}
    while unused:
        r = e if e in unused else min(unused)
        unused -= {mult(i, r) for i in range(h)}
        N = common[r] = [k for k in H if sub(k, r) in hs]
        blocks[r] = [[index(0, b, r, d) for d in N] for b in N]
    T = common[e]
    assert all(sub(x, y) not in hs for x in T for y in T)
    K = [index(0, e, 0, t) for t in H]
    n = len(names)

    # tri[c] is twice the normalized triangle moment at 0,e,c.
    tr = {}
    for c in T:
        row = [index(0, e, c, t) for t in H if sub(t, c) in hs]
        tr[canonical((0, e, c))] = np.bincount(row, minlength=n)
    tri = {c: tr[canonical((0, e, c))] for c in T}
    E = [np.bincount(K, minlength=n), sum(tri.values())]
    rhs = [3, 4]
    for i in (1, 2, 3):
        E.append(np.bincount([v for t, v in zip(H, K) if t // p == i], minlength=n))
        rhs.append(1)
    for i in (2, 3):
        E.append(sum(tri[t] for t in T if t // p == i))
        rhs.append(2)
    for r, rows in blocks.items():
        for b, row in zip(common[r], rows):
            for a in range(4):
                if a in (0, r // p):
                    continue
                values = 2 * np.bincount(
                    [v for t, v in zip(common[r], row) if t // p == a], minlength=n
                )
                if r == e:
                    values -= tri[b]
                if values.any():
                    E.append(values)
                    rhs.append(0)

    # For each t,w there are three choices of the part of d.
    # Record the coincidences c=d and the right side A=2S.
    ip, ix, Ar, Ac, Av = [], [], [], [], []
    for i, t in enumerate(H):
        for j, w in enumerate(H):
            c = sub(e, w)
            if sub(t, c) in hs:
                v = (log[sub(t, c)] - i) % h
                a = index(0, e, c, t)
                ip.append((i * h + j) * h + v)
                ix.append(a)
                for k in range(3):
                    if H[(i + k) % h] // p == (c // p ^ t // p):
                        continue
                    Ar.append((i * h + j) * 3 + k)
                    Ac.append(a)
                    Av.append(2)
            elif c == t:
                for k in range(3):
                    for l in np.flatnonzero(tri[c]):
                        Ar.append((i * h + j) * 3 + k)
                        Ac.append(l)
                        Av.append(tri[c][l])
    assert n == len(names) and set(ix) == set(range(n))

    # Each genuine five-letter word has all five directed steps in H.
    # The array axes are the exponents of t, w and v respectively.
    pos, keys = [], []
    logs = np.full(4 * p, -1, dtype=np.int32)
    logs[H] = np.arange(h)
    c = sub(e, np.array(H))
    for i, t in enumerate(H):
        d = sub(t, np.roll(H, -i))
        s = logs[sub(d[None, :], c[:, None])]
        j, k = np.nonzero(s >= 0)
        code = (i * h + j) * h + k
        pos.append(code.astype(np.int32))
        edges = [0, (j + h // 2) % h, s[j, k], (i + k) % h, (i + h // 2) % h]
        for q in range(5):
            for direction in (1, -1):

                def edge(a):
                    return edges[(q + direction * a) % 5]

                ti = (edge(-1) - edge(0) + h // 2) % h
                wi = (edge(1) - edge(0) + h // 2) % h
                vi = (edge(-2) - edge(-1) + h // 2) % h
                code = np.minimum(code, (ti * h + wi) * h + vi)
        keys.append(code.astype(np.int32))
    jx = np.unique(np.concatenate(keys), return_inverse=True)[1]
    jp = np.concatenate(pos)
    return (
        np.array(ip),
        np.array(ix),
        jp,
        jx.astype(np.int32),
        np.array([Ar, Ac, Av], dtype=np.int64),
        np.array(E, dtype=np.int64),
        np.array(rhs, dtype=np.int64),
    )


def verify(name):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    data = graph(name)
    p = data["p"]
    fifth.P, fifth.HSIZE = p, (p - 1) // 2
    path = Path(__file__).with_name("index6") / f"v4_{p}.txt.xz"
    fifth.verify_seed(matrices(p, data), path, subdivisions=3)


if __name__ == "__main__":
    verify(sys.argv[1] if len(sys.argv) > 1 else "e6s52_p601")
