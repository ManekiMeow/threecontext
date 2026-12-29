"""Restrictions when a singleton feeds a reverse-two column at h=5,m=3,r=4."""
import gzip
import json
from pathlib import Path
from model import total
from verify import residual
from verify_leaf_four import LeafFour, A, mats, tag, pairs, inner

FILE = Path(__file__).with_name('leaf_four_rows.json.gz')
CUTS = ['T1_R1', 'D2', 'P1', 'D5+', 'T5+_R5+', 'twomiss', 'one']
GROUPS = 'bRDLTP'


def fix_rows(model, criterion, n):
    """Match fixed products on a subset of exactly n marked rows."""
    roots = [tag(i) for i in [0, 1, 2]]
    roots += [(g, 0, c) for g in A for c in mats(g)
              if (g, c) not in [(0, 2), (2, 0), (4, 0)]]

    def items(x):
        g, m, c = x
        return [x] if g <= 0 else [x, (g, 1, c)]

    def gram(rows, x, y):
        return total(inner(items(x), items(y), row[-1]) for row in rows)

    selected = [row for row in model.states if criterion(row[0])]
    model.eq.append(total(row[1] for row in selected) - n*model.one)
    if n == 0:
        model.eq.extend(row[1] for row in selected)
    for x, y in pairs(roots):
        model.eq.append(8*gram(selected, x, y) - n*gram(model.states, x, y))


def problem(cut):
    model = LeafFour(3, 4, h=5)

    def number(condition):
        g, k = GROUPS.index(condition[0]), int(condition[1])
        table = model.tables[g]
        if condition.endswith('+'):
            return total(n for j, (n, H, E) in table.items() if j >= k)
        return table[k][0]

    if cut == 'twomiss':
        model.pos.append(total(row[1] for row in model.states if not row[0][0]) - 2*model.one)
    elif cut == 'one':
        fix_rows(model, lambda key: key[0], 7)
        model.eq = [f for f in model.eq if any(f.values())]
    else:
        model.pos.append(total(number(code) for code in cut.split('_')) - model.one)
    model.eq.extend([number('R0'), number('D1')])
    if cut != 'T1_R1':
        model.eq.extend([number('R1'), number('T1')])
    return model


def check():
    with gzip.open(FILE, 'rt') as stream:
        data = json.load(stream)
    for cut in CUTS:
        model = problem(cut)
        c, remainder = residual(model, data[cut])
        upper = c+450*sum(abs(v) for v in remainder.values())
        if upper >= 0:
            raise ValueError(f'No separation for {cut}')
        print(cut, len(model.ids), len(model.blocks), upper)


if __name__ == '__main__':
    check()
