"""Evaluate the reciprocal simplex tests on numerical joint proposals."""

import argparse
from collections import Counter
from itertools import permutations
from math import lcm
from pathlib import Path

import numpy as np

import joint_dual_labels as dual
import joint_six
import joint_two_x
import unequal
from profiles import sym


def scores(s, x, o, d, missed, p, q, refine):
    a, b, c = o
    if missed:
        den = lcm(
            *(t.degree(1)[1] for t in s.views[a, c, b].rows(1, d[::-1]) if t.edges)
        )
    else:
        den = d[0]
    for name, test, scale in [("base", dual.block, 1), ("partial", dual.partial, den)]:
        keys, gram = test(s, o, d, missed, p, q, refine)
        y = (
            np.array(
                [
                    [sum(x[i] * v for i, v in row.items()) for row in line]
                    for line in gram
                ]
            )
            / scale
        )
        # Divide by hD on each partner column, a congruence.
        for j, key in enumerate(keys, len(y) - len(keys)):
            factor = key[1] * (p if key[0] else q)
            y[j, :] /= factor
            y[:, j] /= factor
        yield name, float(np.linalg.eigvalsh(y)[0])


def report(s, x):
    if len(x) < len(s.ids) or not np.isfinite(x).all() or x[0] != 1:
        raise ValueError("Check proposal and model")
    values = {}
    old = len(s.ids)
    for o, v in sorted(s.views.items()):
        for d in sorted({t.degree() for t in v.rows(0)}):
            for missed in (False, True):
                if (o[1] - d[0] if missed else d[0]) < 2:
                    continue
                for p, q in ((1, 2), (1, 1), (2, 1)):
                    for name, ev in scores(s, x, o, d, missed, p, q, True):
                        group = name, "miss" if missed else "hit"
                        key = o, d
                        results = values.setdefault(group, {})
                        results[key] = min(
                            (ev, p, q), results.get(key, (float("inf"), 0, 0))
                        )
    assert old == len(s.ids)
    for group, results in values.items():
        worst = sorted((ev, k, p, q) for k, (ev, p, q) in results.items())
        print(
            group,
            sum(ev < -1e-5 for ev, *_ in worst),
            "of",
            len(worst),
            "below -1e-5. Worst",
            worst[:3],
            flush=True,
        )


def counts(s, x):
    """Report directed mean counts and unordered pair weights in the six models."""
    import joint_catalog
    import six_profiles
    import six_rim

    means = Counter()
    pairs = Counter()
    for o in permutations((10, 10, 11)):
        a, b, _ = o
        v = s.views[o]
        for p in v.pairs.values():
            dest = p.colours[1]
            record = o, dest, bool(p.edges), p.counts
            weight = float(sum(x[i] * t for i, t in p.r.items()))
            if not dest and p.degree()[0] == 6:
                means[a, b] += a * weight
            factor = a * b / 2 if dest else a * (a - 1) / 4
            category = "older" if not six_profiles.keep(record) else "possible"
            if category == "possible":
                if not all(six_profiles.companion(q) for q, _, _ in sym(*record)):
                    category = "companion"
                elif not six_rim.keep(record):
                    category = "rim"
                elif not all(seven(q) for q, _, _ in sym(*record)):
                    category = "common-position"
                elif any(6 in d and 4 in d for _, d in joint_catalog.marks(record)):
                    category = "four-six"
            pairs[category] += weight * factor
    print("directions of sixes", sorted(means.items()), "total", sum(means.values()))
    print(
        "unordered profile weights",
        sorted(pairs.items()),
        "total",
        sum(pairs.values()),
        flush=True,
    )


def seven(record):
    from joint_catalog import marks

    o, dest, edge, n = record
    if o[0] != 11 or not dest or edge or n[2][2] != 3:
        return True
    (_, root), (_, partner) = marks(record)
    return not (root[0] == 6 and partner[1] == 5)


def tables(name):
    if name == "witness":
        return joint_six.profiles()
    if name == "hub":
        return joint_two_x.reduced()
    if name == "only-eleven":
        import joint_one

        return joint_one.rows()
    if name == "sectors":
        import six_profiles

        return six_profiles.current()
    raise ValueError(name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=["witness", "hub", "sectors", "only-eleven"])
    parser.add_argument("file", type=Path)
    args = parser.parse_args()
    with np.load(args.file, allow_pickle=False) as data:
        x = data["x"]
    s = unequal.build((10, 10, 11), records=tables(args.model), twice=True, star=True)
    print("using", len(s.ids), "base coordinates of", len(x), flush=True)
    expected = {"only-eleven": 36730, "sectors": 49382, "hub": 24865, "witness": 54984}
    if len(x) != expected[args.model]:
        raise ValueError("Check file, model and proposal version")
    if args.model != "hub":
        counts(s, x)
    report(s, x)


if __name__ == "__main__":
    main()
