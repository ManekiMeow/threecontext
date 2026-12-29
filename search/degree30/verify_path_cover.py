"""Integer tests when two degree-two neighbourhoods meet in one column."""
from itertools import combinations_with_replacement
import json
from pathlib import Path
from verify_degree_two_star import local as star_local
from verify_two_hall import leading_minors
from collections import Counter


def cases():
    yield (7,), ()
    yield (3,), ()
    for k in (3, 0, 1, 2):
        for masks in combinations_with_replacement((1, 2, 4, 5), k):
            if masks.count(4) > masks.count(1):
                continue
            close = k < 3 or masks in ((1, 2, 4), (1, 2, 5), (2, 5, 5))
            yield masks, (0, 1, 2) if close else ()


def local(case):
    extra, closed = case
    # The fourth column sums the unlisted neighbours of w (mask 7).
    marked = tuple(mask + 8 for mask in extra)
    names, equations, rhs = star_local((marked, closed, False), initial=(3, 6, 15))
    names = [row[:-2] for row in names[:-2]]
    # The A-projection of each extra row can see the fourth column.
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
    # Charge the three possible nonzero A-overlaps at the marked row.
    m = 3 + len(masks[0])
    q = []
    for j in range(m, m+3):
        a, b = 8, 3*j+2
        q.append(2*(matrix[a][b] + matrix[a-1][b] + matrix[a][b-1]))
    minor = list(leading_minors([r[1:] for r in matrix[1:]]))[-1]
    if min(q) <= 0 or 2000*9*minors[-1] <= minor*sum(q):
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
    data = json.loads(Path(__file__).with_name("path_cover.json").read_text())
    for masks, cert in zip(cases(), data, strict=True):
        check(masks, cert)
