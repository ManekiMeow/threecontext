"""Restrictions around a six starting in the eleven. See SIX_RIM.md."""

import json
from fractions import Fraction as Q
from pathlib import Path

import chain_bounds
import joint_catalog
import six_profiles
from profiles import sym


def check_path_floor():
    cap, den, weights = json.loads(Path(__file__).with_name("chain.json").read_text())["2"]
    assert (Q(cap), den, weights[-1]) == (Q(8, 45), 10000, -59793)
    assert list(chain_bounds.equations(2))[-1] == [(3, 6, 1)]
    chain_bounds.verify(2, Q(cap), den, weights)
    mass = 1 - Q(".270") - Q("4.96687889") / 9
    floor = (mass - Q(cap)) * Q(den, -weights[-1])
    assert floor > Q(".0000579")
    assert 1 - Q(".270") - Q(6, 9) > Q(1, 18)
    return floor


def possible(row):
    o, dest, edge, n = row
    if o[0] != 11:
        return True
    (_, d), (_, e) = joint_catalog.marks(row)
    if 6 not in d:
        return True
    b = 1 + d.index(6)
    t = 3 - b
    if not dest:
        if n[t][2] == 3:
            return True
        w, r = n[b][2], n[t][1]
        return not w or r <= (4 if w == 1 else 3 if w == 2 else 2)
    if dest == t and not edge:
        return n[b][2] <= 4
    if dest == b and edge:
        return e[1] < 5 or e[0] <= 5
    return True


def keep(row):
    return all(possible(q) for q, _, _ in sym(*row))


def current():
    return joint_catalog.prune({p for p in six_profiles.current() if keep(p)})


if __name__ == "__main__":
    print("path floor", check_path_floor())
    before = six_profiles.current()
    after = {p for p in before if keep(p)}
    print("companion", joint_catalog.stats(before))
    print("restricted", joint_catalog.stats(after))
    print("pruned", joint_catalog.stats(joint_catalog.prune(after)))
