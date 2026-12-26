"""Verify the exclusion of a reverse-four singleton."""
import gzip
import json
from pathlib import Path

from model import Form, total
from verify import residual
from verify_four_columns import FourColumns
from verify_four_cap import FourCap
from verify_reverse_limit import H, J, D, endpoint_bound


def possible(t, k, a):
    """Bounds from Theorem 3.116x, using k neighbours besides x."""
    if t == H:
        return 2 <= k <= 4 and (k != 2 or a < 2) and (k != 4 or 1 <= a <= 2)
    if t == J:
        return 3 <= k <= 4
    if t == D:
        return 3 <= k <= 4 and (k != 4 or 1 <= a <= 2)
    return True


class Split(FourCap):
    """Carry over the joint projection and add forced coverage inequalities."""

    def __init__(s, t, k, a):
        super().__init__(t, k, a, stage=2)
        types = (H, J) if t == D else (D,)
        coll = [(T, r, v[0]) for T in types for r, v in s.table[T].items()
                if not any(x and y for x, y in zip(s.target, r))]
        if t == D:
            s.pos.append(total(n for T, r, n in coll if T == H) - s.one)
        for i, g in enumerate(s.target):
            if g or possible(t, k+1, a + int(i < s.first_r)):
                continue
            s.pos.append(total(r[i]*n for T, r, n in coll) - s.N[i]*s.one)

    def allowed(s, t, d):
        return super().allowed(t, d) and possible(t, sum(d), sum(d[:s.first_r]))


class Shape(FourColumns):
    """Apply the five exclusions, and impose the new row bounds pointwise."""

    def __init__(s, marked=None):
        super().__init__(marked, stage=6, limits='ABfull')
        c = total(sum(d)*v[0] for d, v in s.table[J].items())
        s.pos.extend([c-9*s.one, 11*s.one-c])
        for (i, j), rows in s.rows.items():
            for row in rows:
                n = row['r']
                for bit, group in [(1, i), (2, j)]:
                    k, types = (3, [D]) if group < s.first_r else (4, [H, J])
                    s.pos.append(k*n - s.hits(row, bit, types))
                if j < s.first_r and not row['flags'][H]:
                    s.eq.append(n)

    @staticmethod
    def hits(row, bit, types):
        return total(row['mom'].get((t, m, -1, -1), Form())
                     for t in types for m in range(4) if m & bit)

    def allowed(s, t, d):
        if not super().allowed(t, d):
            return False
        k, a = sum(d), sum(d[:s.first_r])
        if t == H:
            return (a, k-a) in [(0, 2), (1, 2), (2, 1), (2, 2)]
        if t == D:
            return possible(t, k, a) and a <= 2
        return possible(t, k, a)

    def count_s(s, t, a):
        return total(v[0] for d, v in s.table[t].items() if sum(d[:s.first_r]) == a)

    def common_pair(s):
        s.pos.extend([2*s.one - s.count_s(D, 0), s.one - s.count_s(H, 0)])
        s.eq.append(s.count_s(H, 2) - 3*s.one)
        for (i, j), rows in s.rows.items():
            if j < s.first_r:
                for row in rows:
                    s.eq.append(row['mom'].get((H, 3, -1, -1), Form()) - row['r'])


    def exact_s(s, first=False, final=False):
        """Fix two D-neighbours on the marked S-row or three on all S."""
        for (i, j), rows in s.rows.items():
            for row in rows:
                for bit, group in [(1, i), (2, j)]:
                    if group >= s.first_r or (first and group != 0):
                        continue
                    s.eq.append(s.hits(row, bit, [D]) - (2 if first else 3)*row['r'])
                    if final:
                        s.eq.append(s.hits(row, bit, [H]) - 3*row['r'])


class LastPair(Shape):
    """Two S-rows with no shared D, split R by their shared H-column."""

    def __init__(s, r):
        super().__init__((2, r))
        s.common_pair()
        s.eq.extend(row['r'] for row in s.rows[0, 0] if row['flags'][D])
        d = (2, 0, r, 0)
        s.n_mark = s.common(H, d)
        FourCap.mixed(s, H, d)
        w = [(v, z[0]) for v, z in s.table[D].items() if not v[0] and not v[2]]
        c = total(n for v, n in w)
        s.pos.extend([c - 2*s.one, (6-r)*s.one - c])
        for i in [1, 3]:
            s.pos.append(total(v[i]*n for v, n in w) - s.N[i]*s.one)
        if r == 1:
            s.exact_s(final=True)

    def allowed(s, t, d):
        return super().allowed(t, d) and not (t == D and d[0] == 2)


def tests():
    for t, k, a in [(D, 3, 3), (H, 3, 3), (H, 3, 0), (H, 2, 1), (H, 4, 1)]:
        s = Split(t, k, a)
        yield f'{"HJD"[t]} k={k} a={a}', s, s.n_mark - s.one
    s = Shape()
    yield 'three D missing S', s, s.count_s(D, 0) - 3*s.one
    yield 'two H missing S', s, s.count_s(H, 0) - 2*s.one
    s = Shape((2, 0))
    for t in (H, D):
        n = total(v[0] for d, v in s.table[t].items() if d[0] == 2)
        yield f'pair with two shared {"HJD"[t]}', s, n - 2*s.one

    s = Shape('S')
    s.common_pair()
    s.exact_s(first=True)
    yield 'two D and four H', s, s.m - 4*s.one
    yield 'two D and three H', s, 3*s.one - s.m
    s = Shape('S')
    s.common_pair()
    s.exact_s()
    yield 'three D throughout S, four H at one row', s, s.m - 4*s.one

    for r in (2, 1):
        s = LastPair(r)
        yield f'no shared D, shared H meets {r} in R', s, s.n_mark - s.one


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name('four_shape.json.gz'), 'rt') as stream:
        certificates = json.load(stream)
    for (label, s, form), cert in zip(tests(), certificates, strict=True):
        s.pos.append(form)
        c, rem = residual(s, cert)
        s.pos.pop()
        err = sum(abs(rem.get(i, 0))*endpoint_bound(s, k) for k, i in s.ids.items() if i)
        if c + err >= 0:
            raise ValueError(f"{label} lacks strict separation")
        print(f"{label}   {len(s.ids)} variables   upper bound {c+err}")
