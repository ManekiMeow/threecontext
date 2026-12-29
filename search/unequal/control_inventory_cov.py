"""Check third count moments directly on every population and both orientations."""

from collections import defaultdict

from control import psd_rank
from control_inventory import check_bounds, swap
from joint_inventory import CLASSES
from joint_inventory_cov import KEYS, panel
from unequal import Form


def check():
    count = 0
    for n in check_bounds():
        for idx in range(len(CLASSES)):
            # Use denominator 220 throughout. Move mass inside a class so that
            # t_i^2 varies independently of the class sum where possible.
            second = 0
            gram = defaultdict(Form)
            direct = [[0] * 8 for _ in range(8)]
            for pop in (n, swap(n)):
                masses = [220 if idx < 8 else 200] * pop[idx]
                if len(masses) > 1:
                    masses[0] -= 5
                    masses[-1] += 5
                values = {None: 1}
                values.update({(label, 0): k for label, k in zip(CLASSES, pop, strict=True)})
                for t in masses:
                    second += t**2
                    for k in KEYS:
                        row = gram[k, (CLASSES[idx], 1)]
                        row[0] = row.get(0, 0) + 220 * t * values[k]
                    vec = [t, 220, *(220 * pop[i] for i in (2, 3, 7, 9, 10, 11))]
                    for i, x in enumerate(vec):
                        for j, y in enumerate(vec):
                            direct[i][j] += x * y
            block = panel([(n, Form({0: 2 * 220**2}))], gram, idx, Form({0: second}))
            actual = [[row.get(0, 0) for row in line] for line in block]
            assert actual == [[2 * v for v in line] for line in direct]
            psd_rank(actual)
            count += 1
    print(count, "exact population Grams")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active.")
    check()
