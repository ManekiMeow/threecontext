"""Numerical diagnostics of a saved proposal. These do not verify a certificate."""

import argparse
from pathlib import Path

import numpy as np

import joint_endpoint
import joint_five_cover
import joint_high
import joint_hub
import joint_low
import joint_neighbor_frame
import joint_neighbor_projection
import joint_neighbor_root
import joint_one
import joint_population
import joint_same
import joint_selected
import joint_six
import joint_six_profile
import joint_spectral
import joint_strength
import joint_triples_threshold
import joint_triples_witness
import joint_two_x
import joint_walk


def extra(s, x, name, test, **kwargs):
    """Report violations in omitted families without altering the input tables."""
    n, m, k = len(s.eq), len(s.pos), len(s.blocks)

    def value(r):
        return sum(x[i] * v for i, v in r.items())

    test(s, **kwargs)
    if len(s.ids) != len(x):
        raise ValueError(f"{name} requires additional coordinates")
    error = max(
        (
            abs(value(r)) / max(1, max(map(abs, r.values()), default=0))
            for r in s.eq[n:]
        ),
        default=0,
    )
    eigen = [
        np.linalg.eigvalsh([[value(r) for r in line] for line in b])[0]
        for b in s.blocks[k:]
    ]
    print(
        name,
        "scaled equation error",
        error,
        "least eigenvalue",
        min(eigen, default=0),
        "below -1e-5",
        sum(v < -1.0e-5 for v in eigen),
        "of",
        len(eigen),
    )
    del s.eq[n:], s.pos[m:], s.blocks[k:]


def report(s, x):
    if x.shape != (len(s.ids),) or not np.isfinite(x).all() or x[0] != 1:
        raise ValueError("Check the saved proposal and choice of model")
    weights, centre = joint_population.rows(s)
    labels = sorted({i for i, j in centre})
    for name, predicate in [
        ("has a two", lambda d: min(d) == 2),
        ("has a six or higher", lambda d: max(d) >= 6),
        ("both four", lambda d: d == (4, 4)),
    ]:
        counts = []
        for a in range(3):
            mass = sum(
                sum(x[k] * v for k, v in weights[(i, 0), None].items())
                for i in labels
                if i[0] == a and predicate(i[1])
            )
            counts.append(mass)
        print(
            name,
            "in each context",
            *(round(t, 6) for t in counts),
            "total",
            round(sum(counts), 6),
        )
    extra(s, x, "projected partners", joint_strength.projected, mode="flags")
    extra(s, x, "population projections", joint_spectral.population_projections)
    extra(s, x, "rooted sums", joint_neighbor_root.apply, threshold=3, augment=False)
    extra(s, x, "neighborhood frame", joint_neighbor_frame.apply, threshold=3)
    extra(s, x, "class projections", joint_neighbor_projection.apply, threshold=3)
    extra(s, x, "private thresholds", joint_triples_threshold.apply)
    extra(s, x, "witnesses", joint_triples_witness.apply)
    extra(s, x, "missing endpoints", joint_endpoint.apply, full=True)
    extra(s, x, "center and both neighbor lists", joint_hub.apply, full=True)
    extra(s, x, "compact center tests", joint_hub.reduced)
    for q in (0, 4, 6):
        extra(
            s,
            x,
            f"same-context endpoints threshold {q}",
            joint_same.apply,
            full=True,
            threshold=q,
        )
    if any(key[0] == "pair_t2" for key in s.ids):
        extra(s, x, "walk tallies", joint_walk.apply)
    for j in (1, 2, 3):
        extra(
            s,
            x,
            f"selected matching level {j}",
            joint_selected.apply,
            full=True,
            levels=(j,),
        )
    for o in sorted(s.views):
        if o[0] <= o[2]:
            for level in (1, 2):
                labels, block = joint_selected.build(
                    s, o, level, group=lambda d: (d[0] >= 4, d[1] >= 4)
                )
                if not labels:
                    continue
                G = np.array(
                    [
                        [sum(x[i] * v for i, v in row.items()) for row in line]
                        for line in block
                    ]
                )
                scores = []
                for slots in (5, 7, 8):
                    take = [i for i, (_, _, j) in enumerate(labels) if j < slots]
                    scores.append(np.linalg.eigvalsh(G[np.ix_(take, take)])[0])
                print("matching flags", o, "level", level, "5/7/8 columns", *scores)
    by_mark = {}
    for (o, d, tag), row in joint_endpoint.balances(s):
        value = abs(sum(x[i] * v for i, v in row.items()))
        by_mark[tag] = max((value, o, d), by_mark.get(tag, (0, (), ())))
    for tag, (value, o, d) in sorted(by_mark.items()):
        print("maximum unscaled endpoint error", tag, value, o, d)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    models = {
        "high": joint_high.base,
        "six": joint_six.base,
        "only-eleven": joint_one.base,
        "lists": joint_six_profile.base,
        "sectors": lambda: joint_six_profile.base(sectors=True),
        "witness": lambda: joint_six.base(witness=True),
        "matched": lambda: joint_low.base(matched=True),
        "frames": joint_low.frames,
        "two-x": joint_two_x.base,
        "balanced": lambda: joint_two_x.base(balanced=True),
        "hub": joint_two_x.hub,
    }
    p.add_argument("model", choices=sorted(models))
    p.add_argument("file", type=Path)
    args = p.parse_args()
    with np.load(args.file, allow_pickle=False) as data:
        system = models[args.model]()
        point = data["x"]
        report(system, point)
        if args.model in ("six", "witness"):
            print(
                "unordered profile weights", joint_six_profile.diagnostic(system, point)
            )
            extra(system, point, "into-tens partitions", joint_six_profile.apply)
            extra(system, point, "five positions", joint_five_cover.apply)
