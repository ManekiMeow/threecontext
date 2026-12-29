"""Exercise the marked population Gram on synthetic rational observations."""

from collections import defaultdict

from control import psd_rank
from control_inventory import check_bounds, swap
from joint_inventory import CLASSES
from joint_inventory_cov import panel
from joint_marked_population import append
from unequal import Form


def check(n, idx):
    label = CLASSES[idx]
    side, (b, c) = label
    first, other = sorted({0, 1, 2} - {side})
    gram, marks = defaultdict(Form), defaultdict(Form)
    direct = [[0] * 10 for _ in range(10)]
    second = mixed = 0
    lead = [[0] * 3 for _ in range(2)]
    den = 220
    for pop in (n, swap(n)):
        for r in range(pop[idx]):
            sign = (r < pop[idx] // 2) - (r >= (pop[idx] + 1) // 2)
            t = (220 if side < 2 else 200) + sign
            # Integer multiples of 1/220, varying independently in the two lists.
            m = (220 if first < 2 else 200) * b + 3 - r
            w = (220 if other < 2 else 200) * c - 2 + r
            second += t**2
            mixed += m * w
            for row, y in zip(lead, (m, w), strict=True):
                row[0] += den * y
                row[1] += t * y
                row[2] += y**2
            gram[None, (label, 1)].add({0: den * t})
            for k, cls in enumerate(CLASSES):
                gram[(cls, 0), (label, 1)].add({0: den * t * pop[k]})
                marks[(label, first), cls].add({0: den * m * pop[k]})
                marks[(label, other), cls].add({0: den * w * pop[k]})
            vec = [m, w, t, den, *(den * pop[k] for k in (2, 3, 7, 9, 10, 11))]
            for i, x in enumerate(vec):
                for j, y in enumerate(vec):
                    direct[i][j] += x * y
    base = panel([(n, Form({0: 2 * den**2}))], gram, idx, Form({0: second}))
    a, b = [[Form({0: x}) for x in row] for row in lead]
    result = append(base, idx, marks, a, b, Form({0: mixed}))
    actual = [[row.get(0, 0) for row in line] for line in result]
    assert actual == [[2 * v for v in line] for line in direct]
    psd_rank(actual)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active.")
    counts = check_bounds()
    for n in counts:
        for i in range(len(CLASSES)):
            check(n, i)
    print(len(counts) * len(CLASSES), "exact marked population Grams")
