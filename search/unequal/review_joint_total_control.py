"""Direct vector checks of the total frame and root trace tests."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations
from math import lcm

import control
import control_full
import review_joint as v
import review_joint_total
from control_incidence import mul


def check(s, values, contexts, neighbors, high, vec, P, scale, dot, state, positive):
    blocks = review_joint_total.apply(s)
    direct = defaultdict(Q)
    for A, B, C in permutations(contexts):
        o = tuple(map(len, (A, B, C)))
        for i in A:
            R = neighbors[i] & B
            T = neighbors[i] & C
            h = len(R), len(T)
            if (o, h, 8) not in blocks:
                assert (o, h) > ((len(A), len(C), len(B)), h[::-1])
                continue
            x = vec([i])
            u, w = vec(R), vec(T)
            y, z = P(B, x), P(C, x)
            cols = [
                (B, u),
                (C, w),
                (B, y),
                (C, z),
                (C, P(C, u)),
                (B, P(B, w)),
                (C, P(C, y)),
                (B, P(B, z)),
            ]
            triples = []
            for side, q in cols:
                # The actual frame vectors live in the three context ranges.
                r = q + scale(-1, P([state], q))
                triple = [
                    scale(20, P(A, r)),
                    scale(high - 20, r) if side == B else vec([]),
                    scale(high - 20, r) if side == C else vec([]),
                ]
                triples.append((triple, sum(triple, vec([]))))
            weight = Q(100, len(s.aut) * len(A) * (high - 20))
            for j, (aa, a) in enumerate(triples):
                for k, (bb, b) in enumerate(triples):
                    separate = sum(dot(u, w) for u, w in zip(aa, bb, strict=True))
                    direct[o, h, 8, j, k] += weight * (high * separate - 20 * dot(a, b))
            images = []
            for r in (x, u, w, y, z):
                jr = P([state], r)
                sr = scale(2, sum((P(L, r) for L in contexts), vec([]))) + scale(-3, r + jr)
                images.append((r + scale(-1, jr), P(A, sr)))
            for j, (aa, a) in enumerate(images):
                for k, (bb, b) in enumerate(images):
                    direct[o, h, 5, j, k] += Q(100, len(s.aut) * len(A)) * (
                        (len(A) - 9) * dot(aa, bb) - dot(a, b)
                    )
    for (o, h, n), M in blocks.items():
        out = []
        for i, row in enumerate(M):
            out.append([])
            for j, form in enumerate(row):
                got = sum(c * values[z] for z, c in form.items())
                assert got == direct[o, h, n, i, j], (o, h, n, i, j, got, direct[o, h, n, i, j])
                out[-1].append(got)
        if positive:
            den = lcm(*(x.denominator for line in out for x in line))
            control.psd_rank([[int(x * den) for x in line] for line in out])
    print(
        s.context_sizes,
        sum(n * n for o, h, n in blocks),
        "entries",
        len(blocks) if positive else 0,
        "PSD checks",
        flush=True,
    )


def formal():
    d = v.Check()
    d.run()
    check(d.s, d.values, v.contexts, v.N, 41, v.sumf, v.P, lambda k, x: x.scale(k), v.ip, 31, False)


def real(sizes, G):
    data, s, coords = control_full.instance(sizes, G)
    values = {j: Q(q, coords[0]) for j, q in coords.items()}
    G = data.G
    ctx = list(map(set, data.C))
    geo = control.Geometry(G, [[0] * len(G) for _ in G], data.E, data.C, data.one)
    geo.L = (geo.L * G[-1][-1]) ** 2
    unit = G[-1][-1] * geo.L**4
    check(
        s,
        values,
        ctx,
        data.E,
        60,
        geo.vector,
        lambda C, x: geo.project(x, C),
        mul,
        lambda x, y: Q(geo.inner(x, y), unit),
        data.state,
        True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    formal()
    for case in control.h33, control.asymmetric_h33, control.refined_h33:
        real(*case())
