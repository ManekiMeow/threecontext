"""Small moments of a signed codegree matrix, with one omitted vertex."""

import gzip
import json
import sys
from itertools import combinations, permutations, product
from pathlib import Path

from unequal import Bank, total
from verify import residual


def problem(D, E, k=None, patterns=None):
    if k is None:
        k = 1 + max(max(i, j) for i, j, z in E)
    assert 1 < k < 10
    s = Bank((10, 10, 11))
    r = s.one
    d = [0] * 10
    for i, j, z in E:
        d[i] += 1
        d[j] += 1
    edges = {(min(a, b), max(a, b)): z for a, b, z in E}
    assert len(edges) == D
    known = {} if patterns is None else patterns
    u = {2: 2767, 3: 2829, 4: 2886, 5: 2938}[D]

    def moments(n, group):
        Y = [
            [
                [s.var(group, l, min(i, j), max(i, j)) for i in range(n)]
                for j in range(n)
            ]
            for l in range(5)
        ]
        nodes = [(l, i) for l in range(3) for i in range(n)]
        s.blocks.append([[Y[a + b][i][j] for a, i in nodes] for b, j in nodes])
        nodes = nodes[: 2 * n]
        s.blocks.append(
            [
                [(u * Y[a + b + 1][i][j] - 3000 * Y[a + b + 2][i][j]) for a, i in nodes]
                for b, j in nodes
            ]
        )
        return Y

    Z = moments(k, "small")
    W = moments(1, "rest")
    for Y, mL in [(Z, [[i] for i in range(k)]), (W, [list(range(k, 10))])]:
        for i, L in enumerate(mL):
            for l, c in [(0, 9), (2, 24), (4, 84)]:
                s.eq.append(
                    3**l * Y[l][i][i]
                    - (len(L) * c + (20 * sum(d[j] for j in L) if l == 4 else 0)) * r
                )
    for i in range(k):
        for j in range(i + 1, k):
            s.eq.append(Z[0][i][j] + r)
            a = 9 * Z[2][i][j] + r
            if (i, j) in edges:
                z = edges[i, j]
                s.eq.append(a - 15 * z * r)
            elif (i, j) in known:
                s.eq.append(a - 5 * known[i, j] * r)
            else:
                s.pos.extend([5 * r - a, a + 5 * r])
    s.pos.append(3 * (W[1][0][0] + total(Z[1][i][i] for i in range(1, k))) - 126 * r)
    return s


def check(s, cert):
    c, R = residual(s, cert)
    return c + 90 * sum(abs(x) for x in R.values()) < 0


def attempt(s):
    from generate import round_dual, solve

    q = solve(s)
    if q.z[0] < -1e-8:
        cert = round_dual(s, q, 10**11)
        if check(s, cert):
            return cert


def candidates(D, d):
    k = d + 2 * (D - d)
    for a in range(d + 1):
        star = tuple((0, i, -1 if i <= a else 1) for i in range(1, d + 1))
        m = range(1, k + 1)
        for extra in combinations(combinations(m, 2), D - d):
            n = max((j for i, j in extra), default=d)
            n = max(n, d)
            if set(range(d + 1, n + 1)) - set(sum(extra, ())):
                continue
            perms = [
                (0,) + p + q + r
                for p, q, r in product(
                    permutations(range(1, a + 1)),
                    permutations(range(a + 1, d + 1)),
                    permutations(range(d + 1, n + 1)),
                )
            ]
            for signs in product([-1, 1], repeat=D - d):
                tail = tuple((i, j, s) for (i, j), s in zip(extra, signs))
                if any(
                    tuple(
                        sorted(
                            (min(p[i], p[j]), max(p[i], p[j]), s) for i, j, s in tail
                        )
                    )
                    < tail
                    for p in perms
                ):
                    continue
                E = star + tail
                count = [0] * (n + 1)
                for i, j, s in E:
                    count[i] += 1 if s < 0 else -2
                    count[j] += 1 if s < 0 else -2
                if min(count) < -3:
                    continue
                yield E


def additional(E, *masks):
    return problem(
        4,
        E,
        4 + len(masks),
        {
            (i, j): 1 if m >> i & 1 else -1
            for i in range(4)
            for j, m in enumerate(masks, 4)
        },
    )


def cases(D):
    pending = {
        ((0, 1, -1), (0, 2, 1), (0, 3, 1), (1, 2, -1)): ({2}, ()),
        ((0, 1, -1), (0, 2, -1), (0, 3, 1), (1, 2, 1)): ({0, 6, 1, 9}, (0, 6)),
        ((0, 1, -1), (0, 2, -1), (0, 3, 1), (1, 3, -1)): ({2, 6, 9, 3}, (6, 3)),
        ((0, 1, -1), (0, 2, -1), (0, 3, -1), (1, 2, 1)): ({1, 9}, ()),
    }
    for d in range(D - 2, 5):
        for E in candidates(D, d):
            if D == 4 and E in pending:
                live, pair = pending.pop(E)
                for m in sorted(set(range(16)) - live):
                    yield E, additional(E, m)
                if pair:
                    yield E, additional(E, *pair)
            elif D == 4 and E == ((0, 1, -1), (0, 2, -1), (0, 3, 1), (0, 4, 1)):
                yield E, problem(4, E, 6, {(0, 5): 1})
            else:
                yield E, problem(D, E)
    if D == 4 and pending:
        raise ValueError("coverage")


def run(create=False):
    for D in (4, 5):
        file = Path(__file__).with_name(f"regular_moment{D}.json.gz")
        if create:
            certs = []
            for E, s in cases(D):
                cert = attempt(s)
                if not cert:
                    raise ValueError(E)
                certs.append(cert)
            file.write_bytes(
                gzip.compress(
                    json.dumps(certs, separators=(",", ":")).encode(), mtime=0
                )
            )
        data = json.loads(gzip.decompress(file.read_bytes()))
        count = {}
        for (E, s), cert in zip(cases(D), data, strict=True):
            if not check(s, cert):
                raise ValueError(E)
            d = sum(i == 0 for i, j, z in E)
            count[d] = count.get(d, 0) + 1
        print("verified", D, count)


if __name__ == "__main__":
    run("--generate" in sys.argv)
