"""An exclusion of a three-edge star among degree-two neighbourhoods."""
from collections import Counter
import json
from pathlib import Path

from verify_forest import gram, target
from verify_two_hall import leading_minors


def cases():
    # (additional row masks, columns with a sum equation, flexible masks)
    yield (15,), (), True
    yield (1, 1), (), False
    for extra in ((), (2,), (6,), (14,), (2, 2), (2, 6), (2, 14),
                  (6, 6), (6, 10), (6, 14), (14, 14)):
        yield extra, (0, 1), False
    yield (14, 14, 14), (0,), True
    for k in range(4):
        yield (1,)+(14,)*k, ((0, 1) if k < 3 else (0,)), True


def local(case, initial=(3, 5, 9)):
    count = len(initial)
    extra, closed, flexible = case
    masks = initial + extra
    edges = [tuple(j for j in range(max(initial).bit_length()) if k >> j & 1) for k in masks]
    m = len(edges)
    names = gram(edges)
    for i, mask in enumerate(extra, count):
        # Even if the listed contacts are disjoint, two extra rows
        # can share a neighbour outside the named columns.
        for j in range(count, i):
            for a, b in ((1, 3), (3, 1), (3, 3)):
                r, s = 3*i+a, 3*j+b
                names[r][s] = names[s][r] = ("T", j, i)
        # Flexible 14 or 15 means that columns 3 and 4 (indices 2,3)
        # may be present or absent. Keep both P and overlap entries.
        if flexible and mask in (14, 15):
            for j in (2, 3):
                for a, b in ((1, 2), (2, 1), (2, 2)):
                    r, s = 3*i+a, 3*(m+j)+b
                    names[r][s] = names[s][r] = ("P", i, m+j)
    equations = []
    for i, support in enumerate(edges[:count]):
        eq = Counter({("mass", i): 1})
        for j in support:
            eq["edge", i, m+j] -= 1
        equations.append(eq)
    for j in closed:
        eq = Counter({("mass", m+j): 1})
        for i, support in enumerate(edges):
            if j in support:
                eq["edge", i, m+j] -= 1
        equations.append(eq)
    return names, equations, target(m)


def check(masks, data, initial=(3, 5, 9)):
    names, equations, rhs = local(masks, initial)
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
    data = json.loads(Path(__file__).with_name("degree_two_star.json").read_text())
    for masks, cert in zip(cases(), data, strict=True):
        check(masks, cert)
