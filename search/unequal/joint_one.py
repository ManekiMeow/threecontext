"""One six, starting in the eleven. See JOINT_ONE.md."""

import joint_catalog
import joint_dual_labels
import joint_six_profile
import six_rim
from joint_five_marks import _weights
from profiles import sym


def permitted(row):
    o, dest, edge, n = row
    (_, root), (_, partner) = joint_catalog.marks(row)
    if o[0] == 10:
        return 6 not in root
    # b_* is the unique member of U seen by all three of Y.
    if dest and not edge and root[0] == 6 and n[2][2] == 3:
        return partner[1] <= 4
    return True


def rows():
    return joint_catalog.prune(
        {r for r in six_rim.current() if all(permitted(q) for q, _, _ in sym(*r))}
    )


def fixed(s):
    """The unique six in the eleven is counted in both physical orientations together."""

    def classify(o, d):
        return "I" if o[0] == 11 and 6 in d else ""

    for o, v in sorted(s.views.items()):
        for d in sorted({p.degree() for p in v.rows(0)}):
            if (o, d) > ((o[0], o[2], o[1]), d[::-1]):
                continue
            values = _weights(s, o, d, "I", {"I": 1}, classify)["I"]
            s.eq.extend(x for x in values if x is not None)


def base():
    s = joint_six_profile.base(sectors=True, rows=rows())
    old = len(s.ids)
    fixed(s)
    joint_dual_labels.apply(s, refine=False, variants=("partial",))
    s.dedup()
    if len(s.ids) != old:
        raise ValueError("Unexpected extra variables")
    return s
