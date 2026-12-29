"""Separate a fixed marked proposal from all choices of mixed products.

The replay uses integers and exact decimals. A successful replay says nothing
about another choice of the ordinary moments. See JOINT_LIST_CUT.md.
"""

import argparse
from fractions import Fraction
import gzip
import json
from math import lcm
from pathlib import Path

import joint_five
import joint_incidence
import joint_list_balance
import joint_list_frames
import joint_list_means
import joint_list_variance
import joint_quotient
import unequal

HERE = Path(__file__).parent
SCALE = {"F": 20, "K": 400, "B": 3}


def matrices(s):
    V = joint_list_variance.split(s)
    means = joint_list_means.apply(s)
    return {
        "V": list(V.values()),
        "L": [means[o] for o in V],
        "Q": [means["all"]],
        "F": [means["frame"]],
        "K": list(joint_list_frames.apply(s).values()),
        "B": list(joint_list_balance.apply(s).values()),
    }


def load(case, point):
    with gzip.open(point, "rt") as f:
        data = json.load(f, parse_float=Fraction)
    if data["kind"] != "shifted numerical proposal" or data["case"] != case:
        raise ValueError("unexpected proposal")
    s = unequal.build((10, 10, 11), joint_five.records(case), twice=True)
    joint_incidence.apply(s)
    joint_quotient.apply(s)
    blocks = matrices(s)
    x = [Fraction(data["coordinates"][repr(k)]) for k in s.ids]
    if x[0] != 1 or list(s.ids.values()) != list(range(len(x))):
        raise ValueError("normalization or numbering error")
    free = {j for key, j in s.ids.items() if key[0] == "quotient"}
    return blocks, x, free


def pairs(blocks, names):
    if not names or len(set(names)) != len(names):
        raise ValueError("invalid test groups")
    return [(g, M) for g in names for M in blocks[g]]


def cancel(blocks, free, residual):
    """Express minus the residual using off-diagonal entries by rational elimination."""
    pivots = {}
    for h, (_, M) in enumerate(blocks):
        for i, line in enumerate(M):
            if any(j in free and v for j, v in line[i].items()):
                raise ValueError("the cancellation requires fixed diagonals")
            for j in range(i):
                coeff = {k: Fraction(c) for k, c in line[j].items() if k in free and c}
                if not coeff:
                    continue
                factors = {(h, i, j): Fraction(1)}
                reduce_row(coeff, factors, pivots)
                if coeff:
                    p = min(coeff)
                    z = coeff[p]
                    pivots[p] = ({k: c / z for k, c in coeff.items()},
                                 {k: c / z for k, c in factors.items()})
    factors = {}
    r = {j: Fraction(residual[j]) for j in free if residual.get(j)}
    reduce_row(r, factors, pivots)
    if r:
        raise ValueError("mixed residual is outside the pivot span")
    return factors


def reduce_row(coeff, factors, pivots):
    while coeff and (p := min(coeff)) in pivots:
        z = coeff[p]
        for dst, row in zip((coeff, factors), pivots[p], strict=True):
            for k, a in row.items():
                dst[k] = dst.get(k, 0) - z * a
                if not dst[k]:
                    del dst[k]


def row(blocks, free, witness):
    """Build a necessary scalar row annihilating the mixed coefficients exactly."""
    terms = pairs(blocks, witness["groups"])
    out = unequal.Form()
    cost = 0
    for (g, M), factors in zip(terms, witness["factors"], strict=True):
        if any(len(w) != len(M) or any(type(c) is not int for c in w) for w in factors):
            raise ValueError("invalid integer square")
        for i, line in enumerate(M):
            for j, entry in enumerate(line):
                c = sum(w[i] * w[j] for w in factors)
                if c:
                    out.add(entry, c)
                if i == j:
                    cost += SCALE.get(g, 1) * c
    if cost <= 0:
        raise ValueError("empty witness")

    # A signed entry z G_ij can be added by a nonnegative square with
    # a diagonal cost |z| (G_ii + G_jj) / 2. Clear all denominators.
    correction = cancel(terms, free, out)
    scale = 2 * lcm(*(c.denominator for c in correction.values()))
    out = scale * out
    cost *= scale
    for (h, i, j), c in correction.items():
        g, M = terms[h]
        z = int(scale * c)
        out.add(M[i][j], z // 2)
        out.add(M[j][i], z // 2)
        out.add(M[i][i], abs(z) // 2)
        out.add(M[j][j], abs(z) // 2)
        cost += SCALE.get(g, 1) * abs(z)
    if any(out.get(j) for j in free):
        raise ValueError("mixed coefficient remains")
    return out, cost, len(correction)



def check(blocks, x, free, witness, radius, shift):
    f, cost, count = row(blocks, free, witness)
    norm = sum(abs(c) for i, c in f.items() if i)
    value = sum(c * x[i] for i, c in f.items())
    print("scaled bound", float(value / cost), "extra squares", count)
    print("value", value, "l1", norm, "distance lower bound", float(-value / norm) if norm else None)
    if min(radius, shift) < 0 or value + radius * norm + shift * cost >= 0:
        raise ValueError("no strict separation at this radius and shift")
    print("Separated at radius", radius, "and shift", shift, "with arbitrary mixed products.")


def propose(blocks, x, free, groups):
    import clarabel as cl
    import numpy as np
    from probe_list_means import entries, trial

    cols = {k: i for i, k in enumerate(sorted(free))}
    values = np.asarray(x, dtype=float)
    values[sorted(free)] = 0
    forms = {
        g: [entries(M, values, cols, SCALE.get(g, 1)) for M in blocks[g]]
        for g in groups
    }
    res = trial(forms, groups, False)
    if res.status not in (cl.SolverStatus.Solved, cl.SolverStatus.AlmostSolved):
        raise ValueError("no numerical proposal")
    z = np.asarray(res.z)
    factors = []
    for g, M in pairs(blocks, groups):
        n = len(M)
        size = n * (n + 1) // 2
        i, j = np.tril_indices(n)
        U = np.zeros((n, n))
        U[i, j] = U[j, i] = z[:size] / np.where(i == j, 1, 2**0.5)
        z = z[size:]
        values, vecs = np.linalg.eigh(U / SCALE.get(g, 1))
        factors.append([
            [round(float(c) * 10**10) for c in v * np.sqrt(val)]
            for val, v in zip(values, vecs.T, strict=True) if val > 1e-14
        ])
    if len(z):
        raise ValueError("unexpected dual size")
    return {"groups": groups, "factors": factors}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", choices=("YZ", "XYZ"))
    p.add_argument("--file", type=Path, help="saved proposal")
    p.add_argument("--radius", type=Fraction, default=Fraction(0))
    p.add_argument("--shift", type=Fraction, default=Fraction(0))
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--read", type=Path, help="replay integer squares")
    mode.add_argument("--write", type=Path, help="generate and verify new integer squares")
    p.add_argument("--groups", default="VLQFK", help="matrix groups for generation")
    args = p.parse_args()
    blocks, x, free = load(args.case, args.file or HERE / f"proposal_{args.case}.json.gz")
    if args.read:
        with gzip.open(args.read, "rt") as f:
            witness = json.load(f)
    else:
        witness = propose(blocks, x, free, args.groups)
    check(blocks, x, free, witness, args.radius, args.shift)
    if args.write:
        with args.write.open("xb") as f:
            f.write(gzip.compress(json.dumps(witness, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    main()
