"""Verify an exclusion by integer arithmetic, with no numerical libraries."""
from pathlib import Path
import json

from model import Form, System

DEGREES = [(3, 3), (3, 4), (4, 3), (4, 4)]
EDGE_FLOOR = 104
FILE = Path(__file__).with_name('dual.json')


def problem():
    system = System()
    system.build(DEGREES, EDGE_FLOOR)
    return system


def residual(system, cert):
    result = Form()
    for key, rows in [('equalities', system.eq), ('nonnegative', system.pos)]:
        for w, row in zip(cert[key], rows, strict=True):
            if type(w) is not int or (key == 'nonnegative' and w < 0):
                raise ValueError('bad multiplier')
            result.add(row, w)
    for lower, block in zip(cert['factors'], system.blocks, strict=True):
        if len(lower) != len(block):
            raise ValueError('wrong matrix size')
        for i, row in enumerate(lower):
            if len(row) != i+1 or any(type(x) is not int for x in row):
                raise ValueError('bad row of Gram factor')
            for j in range(i+1):
                if block[i][j] != block[j][i]:
                    raise ValueError('asymmetric block')
                dot = sum(x*y for x, y in zip(row, lower[j]))
                result.add(block[i][j], dot if i == j else 2*dot)
    if system.one != {0: 1} or any(type(v) is not int for v in result.values()):
        raise ValueError('expected integer form with variable 0 fixed to one')
    constant = result.pop(0, 0)
    return constant, result


def verify(system, cert):
    constant, result = residual(system, cert)
    error = 10*sum(abs(v) for v in result.values())
    if constant + error >= 0:
        raise ValueError('no strict separation')
    print(f'{len(system.ids)} variables, {len(system.blocks)} PSD blocks')
    print(f'0 <= weighted sum <= {constant} + {error} = {constant+error} < 0')


if __name__ == '__main__':
    verify(problem(), json.loads(FILE.read_text()))
