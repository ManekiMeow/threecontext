"""Integer bounds at a singleton facing an event with degrees (3,4)."""
import gzip
import json
from pathlib import Path

from model import Form, total
from verify import residual
from verify_four_balanced import Balanced
from verify_four_columns import FourColumns
from verify_four_cap import FourCap
from verify_reverse_limit import ReverseFive, H, J, D, B, endpoint_bound


class ThreeSix(ReverseFive):
    """Two S and seven R rows. Split either group when marking a column."""

    def __init__(s, marked=None, later=False, defer=False):
        s.later = later
        super().__init__(n=2, h=6, marked=marked)
        Balanced.difference(s)
        Balanced.strengthen(s)
        if later:
            if not defer:
                s.row_bounds()
        else:
            for d, (n, mass, *_) in s.table[H].items():
                if sum(d) == 6:
                    s.pos.append(9*n - 25*mass)

    def allowed(s, t, d):
        k = sum(d)
        if t == B:
            return k == 2
        if s.later:
            return 2 <= k <= 5
        return (1 if t == H else 2) <= k <= 6

    def contacts(s, i):
        def hit(t):
            return total(d[i]*v[0] for d, v in s.table[t].items())
        h, j, b = hit(H), hit(J), hit(D)
        return h + j, b, j

    def count(s, t, a):
        return total(v[0] for d, v in s.table[t].items() if sum(d[:s.first_r]) == a)

    def row_bounds(s):
        for (i, j), rows in s.rows.items():
            for row in rows:
                for bit, group in [(1, i), (2, j)]:
                    if group >= s.first_r:
                        continue
                    def hits(t):
                        return total(row['mom'].get((t, m, -1, -1), Form())
                                     for m in range(4) if m & bit)
                    h, d, n = hits(H), hits(D), row['r']
                    s.pos.extend([h-3*n, 4*n-d, 4*n-h])

    def final_bounds(s):
        for (i, j), rows in s.rows.items():
            for row in rows:
                for bit, group in [(1, i), (2, j)]:
                    if group < s.first_r:
                        continue
                    def hits(t):
                        return total(row['mom'].get((t, m, -1, -1), Form())
                                     for m in range(4) if m & bit)
                    h, u, b = hits(H), hits(J), hits(D)
                    a, n = h+u, row['r']
                    s.pos.extend([a-3*n, 4*n-b, h-n, 5*n-a, 5*n-b])
        s.pos.extend([2*s.one-s.count(H, 2), s.one-s.count(H, 0)])


class Column(ThreeSix):
    """Split by a prescribed column, and require W to cover forbidden additions."""

    def __init__(s, t, k, a, later=False):
        b = k - a
        super().__init__((a, b), later=later, defer=True)
        sizes = (a, 2-a, b, 7-b)
        d = tuple(u for u, v in zip((a, 0, b, 0), sizes) if v)
        s.n_mark = FourColumns.common(s, t, d)
        FourCap.mixed(s, t, d)
        types = (H, J) if t == D else (D,)
        w = [(r, v[0]) for T in types for r, v in s.table[T].items()
             if not any(x and y for x, y in zip(d, r))]
        c = total(n for r, n in w)
        low = 2 if later and t != J else 1
        s.pos.extend([c-low*s.one, (9-k-int(t in (H, J)))*s.one-c])
        if k >= 5:
            for i, g in enumerate(d):
                if not g and not (i < s.first_r and t == J):
                    s.pos.append(total(r[i]*n for r, n in w) - s.N[i]*s.one)
        s.row_bounds()
        if later:
            s.final_bounds()


def tests():
    s = ThreeSix('S')
    a, d, _ = s.contacts(0)
    yield 'S, A <= 2', s, 2*s.one-a
    yield 'S, D >= 5', s, d-5*s.one
    yield 'S, A >= 5', s, a-5*s.one
    for t, k, choices in [(J, 6, [0]), (H, 1, [0, 1]), (D, 6, [0, 1, 2])]:
        for a in choices:
            s = Column(t, k, a)
            yield f'{"HJD"[t]} k={k} a={a}', s, s.n_mark-s.one

    s = ThreeSix(later=True)
    yield 'three H meeting both S', s, s.count(H, 2)-3*s.one
    yield 'two H missing S', s, s.count(H, 0)-2*s.one
    s = ThreeSix('R', later=True)
    a, d, j = s.contacts(1)
    yield 'R, A <= 2', s, 2*s.one-a
    yield 'R, B >= 5', s, d-5*s.one
    yield 'R, no H', s, j-a
    yield 'R, A >= 6', s, a-6*s.one
    yield 'R, B >= 6', s, d-6*s.one

    for t, a in [(H, 0), (H, 1), (H, 2), (D, 0), (D, 1)]:
        s = Column(t, 5, a, later=True)
        yield f'{"HJD"[t]} k=5 a={a}', s, s.n_mark-s.one


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name('three_six.json.gz'), 'rt') as stream:
        certificates = json.load(stream)
    for (label, s, form), cert in zip(tests(), certificates, strict=True):
        s.pos.append(form)
        c, rem = residual(s, cert)
        s.pos.pop()
        err = sum(abs(rem.get(i, 0))*endpoint_bound(s, k) for k, i in s.ids.items() if i)
        if c + err >= 0:
            raise ValueError(f"{label} lacks strict separation")
        print(f"{label}   {len(s.ids)} variables   upper bound {c+err}")
