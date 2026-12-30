"""Restrictions at a six, for the minimum-three joint model. See SIX_PROFILES.md."""

from functools import cache

import joint_catalog
import joint_six
import six_into_eleven
from profiles import sym


@cache
def families(a, b, t, k):
    """Lists of the k neighbors in T as subsets of the b-6 missed positions in B."""
    if b == 10:
        if k != 3:
            return ()
        masks = [(1, 2, 4)]
        if t == 11:
            masks.append((0, 1, 2))
    elif k == 4:
        masks = sorted(six_into_eleven.OPEN)
    elif k == 3:
        masks = [p for p in six_into_eleven.patterns(3) if 0 not in p]
    else:
        return ()
    whole = (1 << (b - 6)) - 1
    return tuple(tuple(whole ^ m for m in seq) for seq in masks)


def target(o, d):
    """Zero means no six. Return the target size otherwise."""
    return o[1 + d.index(6)] if 6 in d else 0


def allowed_pair(p):
    o, dest, edge, _ = p
    (a, d), (b, e) = joint_catalog.marks(p)
    targets = [target(a, d), target(b, e)]
    if targets.count(10) == 2:
        return False
    if not dest and targets.count(11) == 2 and (min(d) != 3 or min(e) != 3):
        return False
    return not (edge and o[2] == 11 and d[1] + e[1] > 10)


@cache
def possible(a, b, t, k, case, r, h, v):
    """Inspect one extra event. All sets in this test have at most five positions."""
    for lists in families(a, b, t, k):
        if case == "same":
            for R in range(1 << (b - 6)):
                if R.bit_count() == r and sum(not (L & R) for L in lists) == h:
                    return True
        elif case == "missed":
            for i in range(b - 6):
                if sum((L >> i) & 1 for L in lists) == r:
                    if a == 11 and r == 3 and h > 4:
                        continue
                    return True
        elif case == "neighbor":
            if any(L.bit_count() == r for L in lists) and (a != 11 or h <= 4):
                return True
        elif case == "outside":
            for R in range(1 << (b - 6)):
                if R.bit_count() != r:
                    continue
                smaller = [L for L in lists if not L & ~R]
                cap = 4 if a == 11 else 5 if t == 11 else 6
                if smaller and h + 1 + (len(smaller) > 1) > cap:
                    continue
                if t == 10:
                    if sum(L.bit_count() == v - 1 for L in smaller) > 1:
                        continue
                    if a == 10 and (len(smaller) > 2 or (h >= 4 and len(smaller) > 1)):
                        continue
                return True
        else:
            raise ValueError(case)
    return False


def at_first(p):
    o, dest, edge, n = p
    (_, d), (_, e) = joint_catalog.marks(p)
    if 6 not in d:
        return True
    b = 1 + d.index(6)
    t = 3 - b
    key = o[0], o[b], o[t], d[t - 1]
    if not dest:
        return possible(*key, "same", n[b][1], n[t][2], 0)
    if dest == b:
        if edge:
            return bool(families(*key))
        return possible(*key, "missed", n[t][2], *e)
    if edge:
        return possible(*key, "neighbor", e[1], e[0], 0)
    return possible(*key, "outside", n[b][1], *e)


def keep(p):
    return allowed_pair(p) and all(at_first(q) for q, _, _ in sym(*p))


def profiles():
    return joint_catalog.prune({p for p in joint_six.profiles() if keep(p)})


def companion(p):
    """Additional conditions after restricting the eleven to partition 2-222."""
    o, dest, edge, n = p
    if o[0] != 11:
        return True
    (_, d), (_, e) = joint_catalog.marks(p)
    if 6 not in d:
        return True
    b = 1 + d.index(6)
    t = 3 - b
    if not dest:
        if n[t][2] == 3:
            return (e[t - 1], e[b - 1]) in {(4, 4), (4, 3), (5, 3)}
    elif dest == t:
        if edge:
            return e == (4, 3)
        r = n[b][1]
        if r:
            return e[0] <= 9 - 2 * r
    elif not edge:
        if n[t][2] == 3:
            return e[0] == 3
        return e[0] <= 4
    return True


def current():
    return joint_catalog.prune(
        {p for p in profiles() if all(companion(q) for q, _, _ in sym(*p))}
    )


if __name__ == "__main__":
    before = joint_six.profiles()
    basic = {p for p in before if allowed_pair(p)}
    after = {p for p in basic if keep(p)}
    print("input", joint_catalog.stats(before))
    print("degree and edge restrictions", joint_catalog.stats(basic))
    print("checking the lists", joint_catalog.stats(after))
    print("after pruning", joint_catalog.stats(joint_catalog.prune(after)))
    print("with the companion", joint_catalog.stats(current()))
