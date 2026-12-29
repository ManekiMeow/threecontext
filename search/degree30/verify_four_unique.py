"""Integer certificates for uniqueness of a reverse-four singleton."""
import gzip
import json
from pathlib import Path

from verify import residual
from verify_four_columns import FourColumns
from verify_reverse_limit import H, J, D, endpoint_bound


class FourUnique(FourColumns):
    """Apply the upper bounds on columns and rows of the preceding tests."""

    def __init__(s, a, b):
        super().__init__((a, b), stage=6, limits='ABfull')

    def allowed(s, t, d):
        return super().allowed(t, d) and (t != J or sum(d) <= 4)


def tests():
    for k in (6, 5):
        for a in range(4):
            b = k - 1 - a
            s = FourUnique(a, b)
            # Drop empty groups from the two complementary profiles.
            sides = [(a, 0), (0, 3-a), (b, 0), (0, 6-b)]
            h, d = zip(*(pair for pair in sides if sum(pair)))
            n = s.common(H, h)
            p = s.common(D, d)
            yield f'complementary, k={k}, a={a}', s, n + p - 2*s.one

    for r in (3, 2):
        s = FourUnique(0, r)
        target = (0, r, 0)
        n = s.common(H, target)
        for d, (_, _, _, _, g) in s.table[H].items():
            if d != target:
                s.eq.append(g[s.k, s.k])
        if r == 2:
            s.eq.append(n - s.one)
        yield f'two singletons at x, r={r}', s, None if r == 2 else n - s.one


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name('four_unique.json.gz'), 'rt') as stream:
        certificates = json.load(stream)
    for (label, s, form), cert in zip(tests(), certificates, strict=True):
        if form is not None:
            s.pos.append(form)
        c, rem = residual(s, cert)
        err = sum(abs(rem.get(i, 0))*endpoint_bound(s, k) for k, i in s.ids.items() if i)
        if c + err >= 0:
            raise ValueError(f"{label} lacks strict separation")
        print(f"{label}   {len(s.ids)} variables   upper bound {c+err}")
