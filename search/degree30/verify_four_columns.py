"""Check integer certificates for the reverse-four column and row bounds."""
import gzip
import json
from pathlib import Path

from model import Form, total
from verify import residual
from verify_four_rows import MarkedRow
from verify_reverse_limit import H, J, D, B, endpoint_bound


# Each entry excludes that number of neighbours outside x in the stated type.
FIRST = [(J, 1), (D, 1), (H, 1), (D, 7), (J, 6)]


class FourColumns(MarkedRow):
    """Reuse the marked-row model, deleting column classes only after exclusion."""

    def __init__(s, marked=None, stage=5, limits=''):
        s.stage = stage
        super().__init__(marked)
        s.bounds(limits)

    def allowed(s, t, d):
        if not super().allowed(t, d) or (t, sum(d)) in FIRST[:s.stage]:
            return False
        return s.stage < 6 or sum(d) <= 5

    def count(s, t, k, a=None):
        return total(v[0] for d, v in s.table[t].items()
                     if sum(d) == k and (a is None or d[0] == a))

    def bounds(s, limits):
        for (i, j), rows in s.rows.items():
            for row in rows:
                n = row['r']
                if j >= s.first_r and not any(row['flags']):
                    s.eq.append(n)
                for bit, group in [(1, i), (2, j)]:
                    def contacts(t):
                        return total(row['mom'].get((t, m, -1, -1), Form())
                                     for m in range(4) if m & bit)

                    h, u = contacts(H), contacts(J)
                    a, b = h + u, contacts(D) + contacts(B)
                    s.pos.append(a - 3*n)
                    if group < s.first_r:
                        s.pos.extend([4*n - a, 5*n - b, 8*n - a - b])
                    else:
                        if 'A' in limits:
                            s.pos.append(5*n - a)
                        if 'B' in limits:
                            s.pos.append(5*n - b)
                        s.pos.extend([h - n, 2*n - u])
        if 'full' in limits:
            for (i, j), rows in s.rows.items():
                for row in rows:
                    n = row['r']
                    for bit, group in [(1, i), (2, j)]:
                        if group < s.first_r:
                            continue

                        def contacts(t):
                            return total(row['mom'].get((t, m, -1, -1), Form())
                                         for m in range(4) if m & bit)

                        h, u, b = contacts(H), contacts(J), contacts(D)
                        s.pos.extend([4*n - b, 3*n - h, 8*n - h - u - b])

    def common(s, t, d):
        """Groups entirely adjacent to the specified column must share it."""
        for (i, j), rows in s.rows.items():
            if d[i] == s.N[i] and d[j] == s.N[j]:
                s.eq.extend(row['r'] for row in rows if not row['flags'][t])
        return s.table[t][d][0]


def tests():
    for k, (t, j) in enumerate(FIRST):
        s = FourColumns(stage=k)
        yield f'first {k}', s, s.count(t, j) - s.one

    s = FourColumns('R')
    yield 'R, B >= 5', s, s.r - 5*s.one
    s = FourColumns('R', limits='AB')
    yield 'R, total >= 9', s, s.m + s.r - 9*s.one
    for (i, j), rows in s.rows.items():
        if 1 in (i, j):
            bit = 1 if i == 1 else 2
            for row in rows:
                s.eq.append(total(row['mom'].get((J, m, -1, -1), Form())
                                  for m in range(4) if m & bit) - row['r'])
    yield 'R, one in J, A >= 5', s, s.m - 5*s.one

    s = FourColumns(limits='B')
    for t, name in [(J, 'J'), (D, 'D')]:
        yield f'two degree-two columns in {name}', s, s.count(t, 2) - 2*s.one
    w = total(sum(d)*v[0] for d, v in s.table[J].items())
    yield 'J contacts <= 7', s, 7*s.one - w
    yield 'J contacts >= 12', s, w - 12*s.one
    yield 'six in H, fewer than three in S', s, s.count(H, 6) - s.count(H, 6, 3) - s.one

    s = FourColumns(limits='ABfull')
    for a in range(3):
        yield f'six in D, {a} in S', s, s.count(D, 6, a) - s.one
    for t, name in [(H, 'H'), (D, 'D')]:
        s = FourColumns((3, 3), limits='ABfull')
        yield f'six in {name}, three in S', s, s.common(t, (3, 3, 0)) - s.one

    s = FourColumns((0, 5), stage=6, limits='ABfull')
    e = s.common(J, (0, 5, 0))
    miss = [(d[2], v[0]) for d, v in s.table[D].items() if d[1] == 0]
    s.pos.extend([3*s.one - total(q for k, q in miss), total(k*q for k, q in miss) - s.one])
    yield 'five in J', s, e - s.one


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name('four_columns.json.gz'), 'rt') as stream:
        certificates = json.load(stream)
    for (label, s, form), cert in zip(tests(), certificates, strict=True):
        s.pos.append(form)
        c, rem = residual(s, cert)
        s.pos.pop()
        err = sum(abs(rem.get(i, 0))*endpoint_bound(s, k) for k, i in s.ids.items() if i)
        if c + err >= 0:
            raise ValueError(f"{label} lacks strict separation")
        print(f"{label}   {len(s.ids)} variables   upper bound {c+err}")
