"""A third neighbourhood cannot contain one of the two consecutive pairs."""
from collections import Counter
import gzip
from itertools import combinations, combinations_with_replacement
import json
from math import lcm
from pathlib import Path

from model import Form, System, total
from verify import residual
from verify_degree_two_star import local as star_local
from verify_two_hall import leading_minors


def cases():
    for k in range(6):
        for p in combinations_with_replacement("1245", k):
            yield "".join(p) or "0"


def rows(code):
    return (3, 6, 3) + (() if code == "0" else tuple(map(int, code)))


def local(code, full):
    """The fourth and later rows need not have their own neighbour sums."""
    masks = rows(code)
    m = len(masks)
    closed = (0, 1, 2) if m < 8 else ()
    names, equations, rhs = star_local((masks[2:], closed, False), initial=(3, 6))
    first = len(names)
    for i in range(2, m if full else 3):
        # z_i sums the unlisted B-neighbours of row i.
        extra = [None] * len(names)
        extra[0] = ("zmass", i)
        eq = Counter({("mass", i): 1, ("zedge", i, i): -1})
        for j in range(3):
            if masks[i] >> j & 1:
                eq["edge", i, m+j] -= 1
            extra[3*(m+j)+2] = ("zP", i, j)
            extra[3*(m+j)+3] = ("zT", i, j)
        equations.append(eq)
        for j in range(m):
            if j >= 2:
                extra[3*j+1] = extra[3*j+3] = ("zedge", i, j)
            if i != j:
                extra[3*j+2] = ("zmix", i, j)
        for j in range(2, i):
            extra[first+j-2] = ("zz", j, i)
        for j, v in enumerate(extra):
            names[j].append(v)
        names.append(extra + [extra[0]])
    return names, equations, rhs


def direct(code, full, data):
    names, equations, rhs = local(code, full)
    scale, weights, lower = data
    values = [scale, *weights] + [v for row in lower for v in row]
    if any(type(x) is not int for x in values) or scale <= 0:
        raise ValueError("invalid multiplier")
    if list(map(len, lower)) != list(range(1, len(names)+1)):
        raise ValueError("invalid dimensions")
    matrix = [[lower[max(i,j)][min(i,j)] for j in range(len(names))]
              for i in range(len(names))]
    list(leading_minors(matrix))
    terms = Counter()
    for i, row in enumerate(names):
        for j, tag in enumerate(row):
            if tag is not None:
                terms[tag] += matrix[i][j]
    for eq, w in zip(equations, weights, strict=True):
        for tag, v in eq.items():
            terms[tag] += v*w
    for tag, v in rhs.items():
        terms[tag] -= v*scale
    if any(terms.values()):
        raise ValueError("bad coefficient")


def subsets(indices):
    for k in range(len(indices)+1):
        yield from combinations(indices, k)


A, B = 0, 1


class Variance(System):
    """Project the complement of the displayed rows onto each opposite ray."""

    def __init__(self, code, branch, minimum):
        super().__init__()
        self.masks = masks = rows(code)
        m = len(masks)
        self.r = r = 10-m
        self.row_ids = range(m)
        self.col_ids = range(m, m+3)
        closed = (0, 1, 2)
        names, equations, rhs = star_local((masks[2:], closed, False), initial=(3, 6))

        def f(tag):
            return self.var(tag) if tag is not None else Form()

        self.matrix = [[f(k) for k in row] for row in names]
        self.blocks.append(self.matrix)
        self.eq.extend(total(v*f(k) for k,v in eq.items()) for eq in equations)
        self.eq.append(f("state") - 9*self.one)
        for i in range(m+3):
            t = f(("mass", i))
            self.pos.extend([self.one-t, 44*t-3*self.one])
        self.variance = -1*total(v*f(k) for k,v in rhs.items())
        self.pos.append(self.variance)
        # Complement of the three named columns, in context B.
        self.pos.append(-2*f("state") + 10*total(f(("mass", i)) for i in self.col_ids)
                        - 8*total(f(("mixed", i, j)) for i in self.col_ids
                                  for j in self.col_ids if i != j))
        self.anchors = list(range(3*m+1)) + [3*i+1 for i in self.col_ids]
        self.tables = [self.projected(x, minimum) for x in (A, B)]
        for x in (A, B):
            self.match(x, minimum)
        den = lcm(*range(1, r+1))
        self.pos.append(r*den*self.variance -
                        total((den//d)*q for table in self.tables for _, _, d, _, _, q in table if d))
        if code == "55":
            def count(i):
                return total(z for _, mask, _, z, _, _ in self.tables[B] if i in mask)

            def common(i):
                return total(z for target, mask, _, z, _, _ in self.tables[B]
                             if target is None and 2 in mask and i in mask)

            if branch == 0:
                self.pos.append(count(3) - 5*self.one)
            elif branch == 1:
                self.pos.append(-1*common(3))
            else:
                for i in (3, 4):
                    self.pos.extend([4*self.one-count(i), common(i)-self.one])
        self.eq = [e for e in self.eq if any(e.values())]
        self.pos = [e for e in self.pos if any(e.values())]

    def edge(self, i, j):
        if i > j:
            i, j = j, i
        return i in self.row_ids and j in self.col_ids and (
            self.masks[i] >> (j-len(self.masks)) & 1)

    def supports(self, x):
        """One middle event, by its known contacts among the anchors."""
        if x == A:
            for cols in subsets(self.col_ids):
                allowed = [i for i in self.row_ids if not any(self.edge(i,j) for j in cols)]
                fixed = tuple(i for i in allowed if i < 2)
                for more in subsets([i for i in allowed if i >= 2]):
                    yield None, fixed + more + cols
        else:
            for j in self.col_ids:
                yield j, tuple(i for i in self.row_ids if self.edge(i,j))
            for more in subsets(list(self.row_ids)[2:]):
                yield None, more

    def image(self, x, target, mask):
        """Identify projections of the state, rows, their two projections and columns."""
        out = {0: 0}
        for i in self.row_ids:
            a = 3*i+1
            if i in mask:
                out[a] = out[a+1+x] = a
            elif x == B or i >= 2 or any(self.edge(i,j) for j in mask):
                out[a+2-x] = a+2-x
        for i in self.col_ids:
            if x == A and i in mask:
                out[3*i+1] = 3*i+1
            if target == i:
                out[3*i+1] = 0
        return out

    def gram(self, image, key):
        def h(i, j):
            if i not in image or j not in image:
                return Form()
            u, v = sorted((image[i], image[j]))
            return self.var("h", key, u, v)
        return h

    def projected(self, x, minimum):
        table = []
        r = self.r
        for target, mask in self.supports(x):
            adj = [i for i in self.row_ids if i in mask]
            for d in range(1 if target is not None else r+1):
                degree = len(adj)+d
                if not minimum <= degree <= 9-minimum or len(mask)+d > 9:
                    continue
                key = (x, target, mask, d)
                z = self.var("z", key)
                image = self.image(x, target, mask)
                h = self.gram(image, key)
                labels = sorted(set(image.values()))
                if len(labels) > 1:
                    self.blocks.append([[h(i,j) for j in labels] for i in labels])
                t = h(0, 0)
                self.pos.extend([z-t, 44*t-3*z])
                if degree == 1:
                    self.pos.append(9*z-25*t)
                if degree == 2:
                    self.pos.append(14*z-15*t)

                def square(vec):
                    return total(a*b*h(i,j) for i,a in vec for j,b in vec)

                room = z - total(h(3*i+1, 3*i+1) for i in adj)
                rem = square([(0,1)] + [(3*i+1,-1) for i in adj])
                self.pos.append(d*room-rem if d else room)
                q = [(0,r-3*d)] + [(3*i+1,d-r) for i in adj]
                q.extend((3*i+3-x, 2*d) for i in self.row_ids if i not in mask)
                if d == 0 or d == r:
                    for j in labels:
                        self.eq.append(total(a*h(i,j) for i,a in q))
                table.append((target, mask, d, z, h, square(q)))
        return table

    def match(self, x, minimum):
        table, g = self.tables[x], self.matrix
        self.eq.append(total(z for _, _, _, z, _, _ in table) - 10*self.one)
        # Map anchors with known projections to the corresponding matrix labels.
        known = {0: 0}
        for i in self.row_ids:
            a = 3*i+1
            known[a] = known[a+1+x] = a+1+x
        for i in self.col_ids:
            known[3*i+1] = 3*i+2-x

        def summed(i, j):
            return total(h(i,j) for _, _, _, _, h, _ in table)

        for i in self.anchors:
            for j in self.anchors:
                if i < j:
                    continue
                if i in known:
                    self.eq.append(summed(i,j) - g[known[i]][j])
                elif j in known:
                    self.eq.append(summed(i,j) - g[i][known[j]])
        rest = [i for i in self.anchors if i not in known.values()]
        self.blocks.append([[g[i][j]-summed(i,j) for i in rest] for j in rest])
        if x == B:
            for i in self.col_ids:
                rows = [(z,h) for target, _, _, z, h, _ in table if target == i]
                self.eq.append(total(z for z,_ in rows)-self.one)
                for j in self.anchors:
                    self.eq.append(total(h(0,j) for _,h in rows)-g[3*i+1][j])
        else:
            for i in range(len(self.masks)+3):
                self.pos.append(total(z for _,mask,_,z,_,_ in table if i in mask)-minimum*self.one)
        r = self.r
        den = lcm(*(d*(r-d) for d in range(1,r)))
        self.pos.append(den*self.variance - total((den//(d*(r-d)))*q
                        for _, _, d, _, _, q in table if 0 < d < r))



def verify(code, data):
    kind, cert = data
    if kind in ("S", "M"):
        direct(code, kind == "M", cert)
    elif kind == "V" and len(rows(code)) <= 7:
        branches = range(3 if code == "55" else 1)
        for branch, c in zip(branches, cert, strict=True):
            system = Variance(code, branch, 1)
            constant, rest = residual(system, c)
            if constant + 10*sum(map(abs, rest.values())) >= 0:
                raise ValueError(f"No separation in {code}, branch {branch}")
    else:
        raise ValueError("Invalid tag")


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name("path_exception.json.gz"), "rt") as source:
        table = json.load(source)
    counts = Counter()
    for code in cases():
        verify(code, table[code])
        counts[table[code][0]] += 1
    print("All path profiles verified", dict(counts))
