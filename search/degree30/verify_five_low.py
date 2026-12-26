"""Five rows of B-degree two force an impossible extra row in C."""
from collections import Counter
import gzip
from itertools import combinations_with_replacement, product
import json
from pathlib import Path

from verify_degree_two_star import local
from verify_forest import forest
from verify_two_hall import leading_minors


def cases(code):
    """Sort components from the highest bit down, reversing within each."""
    paths, singles = code.count("2"), code.count("1")
    # Negative codes test seeing both columns of a pair, with all other
    # contacts unrestricted. The number indicates the row, one-based.
    yield -1
    yield -(2*paths+1)
    a = combinations_with_replacement((0,1,2,5), paths)
    b = combinations_with_replacement((0,1), singles)
    for p, q in product(a,b):
        mask = 0
        for j in q:
            mask = 4*mask + j
        for j in p:
            mask = 8*mask + j
        fixed = 3*paths + 2*singles
        if mask.bit_count() + 10-fixed >= 3:
            yield mask


def equations(code, mask, extra):
    """extra=-1 ignores the number of unlisted neighbours of w."""
    edges = forest(code)
    m, n = len(edges), len(edges)+len(code)
    initial = tuple(sum(1 << u for u in row) for row in edges)
    listed = (1 << n)-1 if mask < 0 else mask
    names, eqs, target = local(((listed,), (), False), initial=initial)
    if mask < 0:
        if extra != -1:
            raise ValueError("unexpected extra equation in a flexible case")
        for j in range(n):
            if j in edges[-mask-1]:
                continue
            for a,b in ((1,2),(2,1),(2,2)):
                u, v = 3*m+a, 3*(m+1+j)+b
                names[u][v] = names[v][u] = ("P", m, m+1+j)
    obj = Counter({"state": 1, ("mass", m): m-10})
    for i in range(m):
        obj["mass", i] -= 1
    # All forms in bounds are nonpositive.
    bounds = [target]
    for i in range(m+n+1):
        bounds.append(Counter({("mass", i): 9, "state": -1}))
    if extra < 0:
        return names, eqs, bounds, obj

    row = Counter({("mass", m): 1})
    if extra == 10-n:
        # The A-projection pairs to zero with every unlisted column.
        for j in range(n):
            if not (mask >> j & 1):
                row["P", m, m+1+j] -= 1
    else:
        for j in range(n):
            if mask >> j & 1:
                row["edge", m, m+1+j] -= 1
        if extra:
            # Append the sum z of the unlisted B-neighbours of w.
            row["zew"] = -1
            v = [None]*len(names)
            v[0] = "zm"
            v[3*m+1] = v[3*m+3] = "zew"
            for i in range(m):
                v[3*i+2] = ("zP", i)
            for j in range(n):
                v[3*(m+1+j)+2] = ("zQ", j)
                v[3*(m+1+j)+3] = ("zT", j)
            for i, tag in enumerate(v):
                names[i].append(tag)
            names.append(v+["zm"])
            bounds.append(Counter({"zm": 9, "state": -extra}))
            bounds.append(Counter({"zm": -9, "state": extra-1}))
            if n+extra == 9:
                last = Counter({"state": 8, "zm": -9})
                for j in range(n):
                    last["mass", m+1+j] = -9
                bounds.append(last)
    eqs.append(row)
    return names, eqs, bounds, obj


def check(code, mask, extra, cert):
    names, equalities, bounds, obj = equations(code, mask, extra)
    scale, weights, penalties, lower = cert
    ints = [scale, *weights, *penalties] + [v for row in lower for v in row]
    if any(type(x) is not int for x in ints) or min(scale, *penalties) < 0:
        raise ValueError("invalid multiplier")
    if list(map(len, lower)) != list(range(1, len(names)+1)):
        raise ValueError("invalid matrix dimensions")
    matrix = [[lower[max(i,j)][min(i,j)] for j in range(len(names))]
              for i in range(len(names))]
    list(leading_minors(matrix))
    terms = Counter()
    for i, row in enumerate(names):
        for j, tag in enumerate(row):
            if tag is not None:
                terms[tag] += matrix[i][j]
    for w, eq in zip(weights, equalities, strict=True):
        for tag, v in eq.items():
            terms[tag] += w*v
    for p, bound in zip(penalties, bounds, strict=True):
        for tag, v in bound.items():
            terms[tag] -= p*v
    for tag, v in obj.items():
        terms[tag] -= scale*v
    if any(terms.values()):
        raise ValueError("bad coefficient")


def verify(code, data):
    profiles = checks = 0
    for mask in cases(code):
        certs = data[str(mask)]
        extras = [-1] if "-1" in certs else range(max(0, 3-mask.bit_count()),
                                                  11-len(code)-len(forest(code)))
        for extra in extras:
            check(code, mask, extra, certs[str(extra)])
            checks += 1
        profiles += 1
    print(code, profiles, "masks,", checks, "integer matrices")


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name("five_low.json.gz"), "rt") as source:
        data = json.load(source)
    for code in ("221", "2111"):
        verify(code, data[code])
