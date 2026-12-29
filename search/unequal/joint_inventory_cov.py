"""Third count moments coupled to root probabilities in the population lift."""

from joint_inventory import CLASSES, reverse
from joint_population import rows
from joint_spectral import root
from unequal import Form

# Together with the constant these span every affine function of the populations.
INDEX = (2, 3, 7, 9, 10, 11)
KEYS = (None, *((CLASSES[j], 0) for j in INDEX))


def panel(atoms, gram, idx, second):
    """Twice the Gram of (t_i, 1, selected class counts) over roots i of class idx."""
    leading = [2 * second] + [2 * gram[key, (CLASSES[idx], 1)] for key in KEYS]
    block = [leading] + [[x] + [Form() for _ in KEYS] for x in leading[1:]]
    for n, weight in atoms:
        for v in (n, reverse(n)):
            if not v[idx]:
                continue
            data = (1, *(v[i] for i in INDEX))
            for i, a in enumerate(data, 1):
                for j, b in enumerate(data, 1):
                    if a and b:
                        block[i][j].add(weight, v[idx] * a * b)
    return block


def apply(s):
    """Use after joint_inventory.apply, with or without the marked lift."""
    atoms = [(name[1], Form({j: 1})) for name, j in s.ids.items() if name[0] == "inventory"]
    if not atoms or s.context_sizes != (10, 10, 11):
        raise ValueError("Requires the (10,10,11) inventory lift")
    old = len(s.ids)
    gram, _ = rows(s)
    for idx, (side, d) in enumerate(CLASSES):
        if side == 1:
            continue
        o = (11, 10, 10) if side == 2 else s.context_sizes
        if not any(p.degree() == d for p in s.views[o].rows(0)):
            continue
        second = o[0] * root(s, o, d, "second")
        s.blocks.append(panel(atoms, gram, idx, second))
    if len(s.ids) != old:
        raise ValueError("Missing prior probability coordinates")
