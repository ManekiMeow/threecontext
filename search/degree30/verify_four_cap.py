"""Verify the sharper column degree caps for four reverse contacts."""
import gzip
import json
from pathlib import Path

from model import Form, total
from verify_four_columns import FourColumns
from verify import residual
from verify_four_unique import FourUnique
from verify_reverse_limit import H, J, D, B, gram, inner, endpoint_bound


class FourCap(FourUnique):
    """Distinguish a column with a contacts in S and k-a in R."""

    def __init__(s, t, k, a, stage=0):
        s.stage_cap = stage
        b = k - a
        super().__init__(a, b)
        sizes = (a, 3-a, b, 6-b)
        d = tuple(u for u, v in zip((a, 0, b, 0), sizes) if v)
        s.n_mark = s.common(t, d)
        s.target = d
        if stage:
            s.mixed(t, d)
            s.pos.append(s.one - s.count(J, 2))
            s.pos.append(s.one - s.count(D, 2))
            c = total(sum(r)*v[0] for r, v in s.table[J].items())
            s.pos.extend([c - 8*s.one, 11*s.one - c])
            types = (H, J) if t == D else (D,)
            compatible = [(T, r, v[0]) for T in types for r, v in s.table[T].items()
                          if not any(x and y for x, y in zip(d, r))]
            count = total(n for T, r, n in compatible)
            s.pos.extend([count - (1 if t == J else 2)*s.one,
                          (9-k-int(t in (H, J)))*s.one - count])
            if (t, k) in [(D, 5), (H, 4)]:
                for i in s.I:
                    if not d[i]:
                        s.pos.append(total(r[i]*n for T, r, n in compatible) - s.N[i]*s.one)
                if t == D:
                    s.pos.append(total(n for T, r, n in compatible if T == H) - s.one)
            for T, r, n in compatible:
                if k + sum(r) + (T == H or t == H) >= 10:
                    s.eq.append(n)

    def allowed(s, t, d):
        if not super().allowed(t, d):
            return False
        return sum(d) <= 4 or s.stage_cap == 0 or (s.stage_cap == 1 and t == D)

    def mixed(s, target, d):
        """Project onto the target and the opposite columns sharing a row."""
        types = (H, J) if target == D else (D, B)
        keys = [(target, d)] + [
            (t, r) for t in types for r in s.table[t]
            if any(x and y for x, y in zip(d, r)) or (target == H and t == B)
        ]
        labels = ([(0, i) for i in range(s.k + 1)]
                  + [(side, i) for side in (1, 2) for i in s.I])

        def indices(label):
            side, i = label
            if side == 0:
                return [s.ix(i, 0)] if i < s.k else [1]
            return s.Gopp(H if side == 2 else D, i)

        def proj(t, label):
            side, i = label
            own = 1 if t in (H, J) else 2
            return s.k + 2 + i if side and side != own else i

        def entry(a, b):
            value = total(s.cols[t][r][0][proj(t, a), proj(t, b)] for t, r in keys)
            return inner(s.G, indices(a), indices(b)) - s.sc*value

        s.blocks.append(gram(labels, entry))


class Nonleaf(FourColumns):
    """Mark a single row of S or R, or an arbitrary pair in S."""

    def __init__(s, marked):
        super().__init__(marked, stage=6, limits='ABfull')
        s.pos.append(s.one - s.count(J, 2))
        c = total(sum(r)*v[0] for r, v in s.table[J].items())
        s.pos.extend([c - 8*s.one, 11*s.one - c])

    def allowed(s, t, d):
        if not super().allowed(t, d) or sum(d) > 4:
            return False
        return sum(d) != 2 or (t != D and (t != H or sum(d[:s.first_r]) != 2))

    def degrees(s, index, fixed):
        for (i, j), rows in s.rows.items():
            if index not in (i, j):
                continue
            bit = 1 if index == i else 2
            for row in rows:
                for t, k in fixed:
                    c = total(row['mom'].get((t, m, -1, -1), Form())
                              for m in range(4) if m & bit)
                    s.eq.append(c - k*row['r'])


def tests():
    for t, k, choices in [(H, 5, range(4)), (D, 5, range(3)), (H, 2, [2]), (D, 2, [1, 2])]:
        for a in choices:
            s = FourCap(t, k, a)
            yield f'{"HJD"[t]} k={k} a={a}', s, s.n_mark - s.one
    s = FourCap(D, 5, 3, stage=1)
    yield 'D k=5 a=3', s, s.n_mark - s.one
    for t, k, choices in [(D, 2, [0]), (J, 2, [0]), (H, 4, [0, 3]), (D, 4, [0, 3])]:
        for a in choices:
            s = FourCap(t, k, a, stage=2)
            yield f'{"HJD"[t]} k={k} a={a}', s, s.n_mark - s.one

    s = Nonleaf('S')
    s.degrees(0, [(H, 3)])
    yield 'S, five in B', s, s.r - 4*s.one
    s = Nonleaf('R')
    s.degrees(1, [(D, 3), (J, 2)])
    yield 'R, five in A', s, s.m - 5*s.one
    s = Nonleaf((2, 0))
    n = total(row['r'] for row in s.rows[0, 0] if not row['flags'][H])
    yield 'pair in S missing H', s, n - 2*s.one


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name('four_cap.json.gz'), 'rt') as stream:
        certificates = json.load(stream)
    for (label, s, form), cert in zip(tests(), certificates, strict=True):
        if form is not None:
            s.pos.append(form)
        c, rem = residual(s, cert)
        err = sum(abs(rem.get(i, 0))*endpoint_bound(s, k) for k, i in s.ids.items() if i)
        if c + err >= 0:
            raise ValueError(f"{label} lacks strict separation")
        print(f"{label}   {len(s.ids)} variables   upper bound {c+err}")
