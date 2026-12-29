"""Degree bounds at the other neighbour u when b sees only x,u."""
import gzip
import json
from pathlib import Path

from model import total
from verify import residual
from verify_leaf_four import LeafFour

FILE = Path(__file__).with_name('leaf_gap.json.gz')
STAGES = (4, 5, 2, 3)


def cases():
    for h in range(5, 9):
        for m in range(2, h):
            for r in range(2, 9 - m):
                if (h, m, r) == (5, 4, 3):
                    for k in range(1, 6):
                        yield h, m, r, k, None
                elif (h, m, r) == (7, 4, 4):
                    for stage in range(len(STAGES) + 1):
                        yield h, m, r, None, stage
                elif h == m + 1 or m >= 5 or r >= 5 or m + r >= 8:
                    yield h, m, r, None, None


def problem(h, m, r, k, stage):
    model = LeafFour(m, r, k, h)
    if stage is not None:
        for i, g in enumerate(STAGES):
            desired = 2 if g == 3 else 3
            bad = total(n for j, (n, H, E) in model.tables[g].items() if j != desired)
            if i == stage:
                model.pos.append(bad-model.one)
                break
            model.eq.append(bad)
    return model


def check():
    with gzip.open(FILE, 'rt') as stream:
        data = json.load(stream)
    for case, cert in zip(cases(), data, strict=True):
        model = problem(*case)
        c, remainder = residual(model, cert)
        upper = c + 450 * sum(abs(v) for v in remainder.values())
        if upper >= 0:
            raise ValueError(f'No separation for {case}')
        h, m, r, k, stage = case
        label = f's{stage}' if stage is not None else (k or '-')
        print(h, m, r, label, len(model.ids), len(model.blocks), upper)


if __name__ == '__main__':
    check()
