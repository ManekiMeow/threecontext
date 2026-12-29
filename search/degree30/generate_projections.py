"""Find a separator by minimizing a common additive relaxation.

Optional. All numerical steps, including the choice of a subset of equations,
only propose multipliers. Verification uses all original integer forms.
"""
import json

import numpy as np

from generate import solve, scale, round_dual
from model import System
from verify_projections import FILE, problem, verify


def select_equations(rows):
    pivots = {}
    keep = []
    for index in sorted(range(len(rows)), key=lambda i: len(rows[i])):
        q = {i: float(v) for i, v in rows[index].items() if v}
        while q:
            p = max(q)
            if p not in pivots:
                pivots[p] = {i: v/q[p] for i, v in q.items()}
                keep.append(index)
                break
            x = q[p]
            for i, w in pivots[p].items():
                y = q.get(i, 0) - x*w
                if abs(y) < 1e-8:
                    q.pop(i, None)
                else:
                    q[i] = y
    return keep


def generate(s, check=verify):
    relaxed = System()
    relaxed.ids = dict(s.ids)
    u = relaxed.var('eps')
    keep = select_equations(s.eq)
    relaxed.eq = [s.eq[i] for i in keep]
    relaxed.pos = [row + scale(row)*u for row in s.pos]
    relaxed.blocks = [[[x+u if i == j else x for j, x in enumerate(row)]
                       for i, row in enumerate(block)] for block in s.blocks]
    objective = np.zeros(len(relaxed.ids))
    objective[-1] = 1
    ans = solve(relaxed, objective, refine=True)
    cert = round_dual(relaxed, ans)
    multipliers = [0]*len(s.eq)
    for i, y in zip(keep, cert['equalities'], strict=True):
        multipliers[i] = y
    cert['equalities'] = multipliers
    check(s, cert)
    return cert


if __name__ == '__main__':
    FILE.write_text(json.dumps(generate(problem()), separators=(',', ':')) + '\n')
