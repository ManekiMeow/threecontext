"""Verify the marked-row bounds at a singleton with four reverse contacts."""
import gzip
import json
from pathlib import Path

from model import Form, total
from verify import residual
from verify_four_balanced import Balanced
from verify_reverse_limit import ReverseFive, H, J, D, B, endpoint_bound, gram


class MarkedRow(ReverseFive):
    """Distinguish a single arbitrary row of S or R in the pair projections."""

    def __init__(s, marked):
        super().__init__(n=3, h=7, marked=marked)
        Balanced.difference(s)
        Balanced.strengthen(s)
        i = 0 if marked == 'S' else 1

        def contacts(groups):
            return total(d[i] * row[0] for t in groups for d, row in s.table[t].items())

        s.m = contacts([H, J])
        s.r = contacts([D])
        s.hits_H = contacts([H])
        s.hits_J = contacts([J])

    def allowed(s, t, d):
        return sum(d) + int(t in (H, B)) <= 7


def bounds(s, include_j=False):
    """Apply the marked-row degree results to both rows of each pair."""
    for (i, j), rows in s.rows.items():
        for row in rows:
            r = row['r']
            for bit, group in [(1, i), (2, j)]:
                def degree(groups):
                    return total(row['mom'].get((t, m, -1, -1), Form())
                                 for t in groups for m in range(4) if m & bit)

                m = degree([H, J])
                d = degree([B, D])
                s.pos.append(m - 3*r)
                if group < s.first_r:
                    s.pos.extend([4*r - m, 5*r - d, 8*r - m - d])
                elif include_j:
                    s.pos.extend([degree([H]) - r, 2*r - degree([J])])


class PairDistance(MarkedRow):
    """Upper bound on pairs with no shared column in H, J or D."""

    def __init__(s):
        super().__init__(None)
        bounds(s)

    def far(s, i):
        return next(v for v in s.rows[i, 1] if not any(v['flags']))

    def unique(s):
        """At most one S-R pair is far. Subtract its fixed Gram block."""
        row = s.far(0)

        def difference(i, j):
            return s.G[i][j] - s.sc*row['entry'](('f', i), ('f', j))

        s.blocks.append(gram(range(7), difference))


def tests():
    """Each additional form is nonnegative under the indicated violation."""
    s = MarkedRow('S')
    yield 'S, A <= 2', s, 2*s.one - s.m
    yield 'S, A >= 5', s, s.m - 5*s.one
    yield 'S, B >= 6', s, s.r - 5*s.one
    yield 'S, total >= 9', s, s.m + s.r - 8*s.one
    s = MarkedRow('R')
    yield 'R, A <= 2', s, 2*s.one - s.m
    yield 'R, H = 0', s, -1*s.hits_H
    yield 'R, J = 3', s, s.hits_J - 3*s.one
    bounds(s)
    yield 'R, A >= 6', s, s.m - 6*s.one
    yield 'R, B >= 6', s, s.r - 6*s.one

    s = PairDistance()
    yield 'R-R far pair', s, s.far(1)['r'] - 2*s.one
    s.unique()
    yield 'S-R far pair', s, s.far(0)['r'] - s.one

    s = MarkedRow('S')
    bounds(s, include_j=True)
    b = s.ix(0, 9)
    s.eq.append(s.G[b][b])
    far = next(v for v in s.rows[0, 1] if not any(v['flags']))
    yield 'S-S far pair', s, far['r'] - s.one


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name('four_rows.json.gz'), 'rt') as stream:
        certificates = json.load(stream)
    for (label, s, form), cert in zip(tests(), certificates, strict=True):
        s.pos.append(form)
        c, rem = residual(s, cert)
        s.pos.pop()
        err = sum(abs(rem.get(i, 0))*endpoint_bound(s, k) for k, i in s.ids.items() if i)
        if c + err >= 0:
            raise ValueError(f"{label} lacks strict separation")
        print(f"{label}   {len(s.ids)} variables   upper bound {c+err}")
