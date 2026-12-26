"""Upper bounds on the total mass of selected degree-two rows."""
from collections import Counter
import json
from pathlib import Path

from verify_forest import check_identity, forest

# Units of 1/1000 for the sum of t_i = 9 p_i.
LIMITS = {
    '3': 2500, 'S': 2500, '21': 2715, '111': 2715,
    '211': 3500, '22': 3500, '1111': 3550,
    '311': 4285, '221': 4285, '2111': 4285,
    **{f'z{k}': 4500 for k in range(1, 5)},
}


def check(code, data):
    extra = code.startswith('z')
    edges = forest('1111' if extra else code)
    m = len(edges)
    if extra:
        # Row z meets the first k pairs once each, and may also meet
        # columns outside the listed eight. No row sum is used for z.
        edges.append(tuple(2*i for i in range(int(code[1]))))
    rhs = Counter({'state': LIMITS[code]})
    for i in range(len(edges)):
        rhs['mass', i] = -9000
    check_identity(code, edges, m, data, rhs)


if __name__ == '__main__':
    data = json.loads(Path(__file__).with_name('low_mass.json').read_text())
    for code in LIMITS:
        check(code, data[code])
