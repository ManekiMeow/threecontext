"""Third count moments with both neighbor masses retained at the marked root."""

from joint_inventory import CLASSES
from joint_inventory_cov import INDEX, panel
from joint_neighbor_frame import mass_count
from joint_population import rows
from joint_spectral import reversed_root, root
from unequal import Form


def append(base, idx, marks, direct, opposite, mixed):
    """Add M_B(i),M_C(i) before t_i and the seven population columns."""
    label = CLASSES[idx]
    x, y = sorted({0, 1, 2} - {label[0]})

    def enter(target, leading):
        return [2 * f for f in leading] + [2 * marks[(label, target), CLASSES[k]] for k in INDEX]

    m, t, u = direct
    n, w, v = opposite
    left = enter(x, [u, mixed, t, m])
    right = enter(y, [mixed, v, w, n])
    return [left, right] + [[left[j], right[j]] + row for j, row in enumerate(base, 2)]


def apply(s):
    """Use after joint_inventory.apply. Includes the inventory covariance as a principal block."""
    atoms = [(name[1], Form({j: 1})) for name, j in s.ids.items() if name[0] == "inventory"]
    if not atoms or s.context_sizes != (10, 10, 11):
        raise ValueError("Requires the (10,10,11) inventory lift")
    old = len(s.ids)
    gram, _ = rows(s)
    marks = mass_count(s)
    for idx, (side, d) in enumerate(CLASSES):
        if side == 1:
            continue
        o = (11, 10, 10) if side == 2 else s.context_sizes
        if not any(p.degree() == d for p in s.views[o].rows(0)):
            continue
        a = o[0]
        base = panel(atoms, gram, idx, a * root(s, o, d, "second"))
        other, e = reversed_root(o, d)
        direct = [a * root(s, o, d, k) for k in ("m", "y", "mass2")]
        opposite = [a * root(s, other, e, k) for k in ("m", "y", "mass2")]
        mixed = a * root(s, o, d, "mass_mix")
        s.blocks.append(append(base, idx, marks, direct, opposite, mixed))
    if len(s.ids) != old:
        raise ValueError("Missing prior probability coordinates")
