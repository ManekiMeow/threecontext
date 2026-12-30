"""Find integer aggregate-projector exclusions by alternating projections.

Requires NumPy. Run with candidate JSON paths and an output path.
The standard-library verifier checks each successful result.
"""
import argparse
from pathlib import Path

import numpy as np

from multiplier_aggregate import check_graph, signed_orbits, verify


def search(p, e, rounds=300):
    labels, count = signed_orbits(p, e)
    sizes = [len(t) for t in labels.values()]
    signs = np.concatenate([np.array(t, dtype=int).ravel() for t in labels.values()])
    ids = np.abs(signs)
    signs = np.sign(signs)
    freq = np.maximum(1, np.bincount(ids, minlength=count+1))
    base = np.concatenate([(np.eye(len(t)) - (0.751 if r == 1 else 0)).ravel()
                           for r, t in labels.items()])
    offsets = np.cumsum([0] + [n*n for n in sizes])
    pieces = []
    for i, (r, t) in enumerate(labels.items()):
        n = len(t)
        if n:
            P = np.eye(n) - (0 if r == 1 else 1/n)
            pieces.append((slice(offsets[i], offsets[i+1]), n, P, np.eye(n) - P))

    # Douglas-Rachford with two sets: the signed affine space and the
    # product of PSD cones compressed to the required subspaces.
    x = base.copy()
    for iteration in range(rounds):
        values = np.bincount(ids, weights=(x - base) * signs, minlength=count+1) / freq
        projection = base + signs * values[ids]
        reflected = 2 * projection - x
        minimum = 1.0
        for s, n, P, complement in pieces:
            M = reflected[s].reshape(n, n)
            w, V = np.linalg.eigh(P @ M @ P + complement)
            low = w < 1e-3
            correction = (V[:, low] * (1e-3 - w[low])) @ V[:, low].T
            x[s] += reflected[s] + correction.ravel() - projection[s]
            if iteration % 5 == 0:
                M = projection[s].reshape(n, n)
                minimum = min(minimum, np.linalg.eigvalsh(P @ M @ P + complement)[0])
        if iteration % 5 == 0 and minimum > 1e-4:
            coeff = [round(float(z * 10**6)) for z in values[1:]]
            verify(p, e, coeff)
            return coeff
    return None


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("candidates", type=Path, nargs="+")
    args = parser.parse_args()
    with args.output.open("x") as f:
        for p, e in sorted({check_graph(path) for path in args.candidates}):
            coeff = search(p, e)
            if coeff is None:
                print(f"No certificate found for p={p}, e={e}.")
            else:
                print(p, e, *coeff, file=f)
