"""Check the orthogonal changes of basis on the positive examples and complex fixture."""

from collections import Counter
from types import SimpleNamespace

import control
import control_endpoint
import joint_endpoint
import joint_hub
import joint_sectors
import joint_selected
from control_full import instance


def group(d):
    return d[0] >= 4, d[1] >= 4


def blocks(s, physical):
    for o in sorted(s.views):
        if o[1] <= o[2]:
            yield o, "hub", joint_hub.build(s, o, group)
            yield o, "end", joint_endpoint.build(s, o, group)
        if o[0] <= o[2] and physical:
            yield o, "match", joint_selected.build(s, o, 2, group)


def check(s, values, *_, physical):
    def value(row):
        return sum(values[i] * k for i, k in row.items() if k)

    def evaluate(matrix):
        return [[value(row) for row in line] for line in matrix]

    stats = Counter()
    n = len(s.ids)
    for o, mode, (labels, gram) in blocks(s, physical):
        if not labels:
            continue
        incoming = joint_hub.compact(labels, gram) if mode == "hub" else gram
        raw = evaluate(incoming)
        local = SimpleNamespace(eq=[])
        parts = [
            evaluate(part)
            for part in joint_sectors.change(local, o, mode, labels, gram)
        ]
        assert sum(map(len, parts)) == len(raw)
        for row in local.eq:
            assert value(row) == 0, (o, mode, value(row))
        if physical:
            rank = control.psd_rank(raw)
            assert sum(map(control.psd_rank, parts)) == rank, (o, mode, rank)
        stats["inputs"] += 1
        stats["outputs"] += len(parts)
        stats["entries"] += sum(len(b) ** 2 for b in parts)
        stats["zeros"] += len(local.eq)
    assert len(s.ids) == n
    print(s.context_sizes, "PSD" if physical else "formal", dict(stats), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for example in control.h33, control.asymmetric_h33, control.refined_h33:
        _, s, values = instance(*example())
        check(s, values, physical=True)
    control_endpoint.formal(check)
