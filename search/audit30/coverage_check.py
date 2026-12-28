"""Require a disjoint, exhaustive partition of every permitted condition."""

from arithmetic import exclusions
from base.rebuild import modules
from middle import FAMILY
from high.check_high import SOURCES


def coverage(s, leaf):
    used = exclusions(s)
    groups = [set(modules), FAMILY, {k[:-3] for k in SOURCES}]
    assert len(set.union(*groups)) == sum(map(len, groups)) == 22
    active = {k: len(v) - len(used[k]) for k, v in s.origins.items()}
    assert active == {"pos": 147729 + int(leaf), "eq": 27630, "blocks": 20186}, active
    for kind, origins in s.origins.items():
        for i, (name, line) in enumerate(origins):
            assert name.removesuffix(".py") in set.union(*groups)
            if i in used[kind]:
                assert (
                    (name, line) in {("pencil.py", 19), ("pencil.py", 21), ("fastcancel.py", 58)}
                    or name == "coupled.py"
                    and 158 <= line <= 163
                )
    entries = sum(len(m) ** 2 for j, m in enumerate(s.blocks) if j not in used["blocks"])
    assert entries == 4801174, entries
    print("Coverage", active, "full matrix entries", entries, flush=True)
