"""Deficit of m low rows combined with p additional rows (Theorem 3.93x)."""
from collections import Counter
from itertools import combinations_with_replacement
import json
from pathlib import Path

from verify_forest import check_identity, forest

# m: number p of additional rows, lower bound in thousandths, forest patterns.
BOUNDS = {
    2: (2, 250, ('11', '2')),
    3: (1, 380, ('111', '21')),
    4: (2, 620, ('1111', '211', '22')),
    5: (1, 750, ('2111', '221')),
}


def contacts(code):
    """Contact sets of a further row containing no complete pair."""
    paths, singles = code.count('2'), code.count('1')
    choices = ((), (0,), (1,), (0, 2))
    for parts in combinations_with_replacement(choices, paths):
        base = tuple(3*i+j for i, part in enumerate(parts) for j in part)
        for k in range(singles+1):
            yield base + tuple(3*paths+2*i for i in range(k))


def cases():
    for m, (p, b, patterns) in [*BOUNDS.items(), (2, (3, 360, ('2',)))]:
        for code in patterns:
            for contact in contacts(code):
                key = code + 'x' + str(sum(1 << i for i in contact))
                if p == 3:
                    key = 'path-' + key
                edges = forest(code) + [contact]
                rhs = Counter({'state': 1000*(m+p)-b, ('mass', m): -9000*p})
                for i in range(m):
                    rhs['mass', i] = -9000
                yield key, edges, m, rhs


if __name__ == '__main__':
    data = json.loads(Path(__file__).with_name('deficit.json').read_text())
    for key, edges, m, rhs in cases():
        check_identity(key, edges, m, data[key], rhs)
