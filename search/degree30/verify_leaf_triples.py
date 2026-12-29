"""An expansion certificate for three rows including a singleton."""
from collections import Counter
import json
from pathlib import Path

from verify_forest import gram, target
from verify_two_hall import leading_minors


CASES = ((1, 7, 11), (1, 7, 14), (1, 6, 11, 2), (1, 6, 11, 3),
         (1, 6, 11, 10), (1, 6, 11))


def local(masks):
    edges = [tuple(j for j in range(4) if k >> j & 1) for k in masks]
    m = len(edges)
    rows = []
    # Rows 0,1,2 are confined. The fourth row may have other neighbours.
    for i, support in enumerate(edges[:3]):
        eq = Counter({("mass", i): 1})
        for j in support:
            eq["edge", i, m+j] -= 1
        rows.append(eq)
    if masks == (1, 6, 11):
        # The previous three tests prove confinement of column 1.
        rows.append(Counter({("mass", m+1): 1, ("edge", 1, m+1): -1,
                             ("edge", 2, m+1): -1}))
    return gram(edges), rows, target(m)


def check(masks, data, model=local):
    names, equations, rhs = model(masks)
    scale, weights, lower = data
    values = [scale, *weights, *[x for r in lower for x in r]]
    if any(type(x) is not int for x in values) or scale <= 0:
        raise ValueError("invalid multiplier")
    if list(map(len, lower)) != list(range(1, len(names)+1)):
        raise ValueError("invalid matrix dimensions")
    matrix = [[lower[max(i,j)][min(i,j)] for j in range(len(names))]
              for i in range(len(names))]
    minors = list(leading_minors(matrix))
    terms = Counter()
    for i, row in enumerate(names):
        for j, key in enumerate(row):
            if key is not None:
                terms[key] += matrix[i][j]
    for eq, w in zip(equations, weights, strict=True):
        for key, v in eq.items():
            terms[key] += v*w
    for key, v in rhs.items():
        terms[key] -= v*scale
    if any(terms.values()):
        raise ValueError("bad coefficient")
    print(f"{masks}  {len(minors)} positive leading minors, scale {scale}")


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("leaf_triples.json").read_text())
    for masks, cert in zip(CASES, data, strict=True):
        check(masks, cert)
