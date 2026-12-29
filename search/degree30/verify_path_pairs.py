"""At most one exceptional row outside a two-edge path."""
from itertools import combinations_with_replacement
import json
from pathlib import Path
from verify_degree_two_star import local as star_local
from verify_two_hall import leading_minors
from collections import Counter


def cases():
    codes = (1, 2, 4, 5)
    # First exclude three exceptional rows.
    yield (3, 3), ()
    yield (3, 6), ()
    for k in (3, 6):
        for pair in combinations_with_replacement(codes, 2):
            if k == 6 and pair.count(4) > pair.count(1):
                continue
            closed = (1,) if pair.count(2) < 2 else ()
            yield (k,) + pair, closed
        for extra in [()] + [(j,) for j in codes]:
            yield (k,) + extra, (0, 1, 2)


def local(case):
    extra, closed = case
    marked = tuple(mask + 8 for mask in extra)
    names, equations, rhs = star_local((marked, closed, False), initial=(3, 6, 11))
    names = [row[:-2] for row in names[:-2]]
    for i in range(3, 3+len(extra)):
        a = 3*i+2
        names[a][-1] = names[-1][a] = ("P", i, 6+len(extra))
    return names, equations, rhs


def check(masks, data):
    names, equations, rhs = local(masks)
    scale, weights, lower = data
    values = [scale, *weights, *[x for r in lower for x in r]]
    if any(type(x) is not int for x in values) or scale <= 0:
        raise ValueError("invalid multiplier")
    if list(map(len, lower)) != list(range(1, len(names)+1)):
        raise ValueError("invalid matrix dimensions")
    matrix = [[lower[max(i,j)][min(i,j)] for j in range(len(names))]
              for i in range(len(names))]
    minors = list(leading_minors(matrix))
    m = 3 + len(masks[0])
    q = []
    for i, mask in enumerate((3,) + masks[0], 2):
        if mask not in (3, 6):
            continue
        for j in range(3):
            if mask >> j & 1:
                a, b = 3*i+2, 3*(m+j)+2
                q.append(2*(matrix[a][b] + matrix[a-1][b] + matrix[a][b-1]))
    minor = list(leading_minors([r[1:] for r in matrix[1:]]))[-1]
    if min(q) <= 0 or 7000*9*minors[-1] <= minor*sum(q):
        raise ValueError("insufficient signed overlap")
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
    data = json.loads(Path(__file__).with_name("path_pairs.json").read_text())
    for masks, cert in zip(cases(), data, strict=True):
        check(masks, cert)
