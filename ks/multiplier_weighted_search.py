"""Optional NumPy generator for the weighted all-H certificate.

Run with an unused output path. The verifier uses standard Python.
"""

import argparse
import json
from pathlib import Path

import numpy as np

from multiplier_aggregate import signed_orbits
from multiplier_weighted import cyclic_order, verify


def search(p=1153, e=6):
    order = cyclic_order(p, e)
    logs = {x: j for j, x in enumerate(order)}
    h = len(order)
    labels, count = signed_orbits(p, e)
    sizes = [len(t) for t in labels.values()]
    signs = np.concatenate([np.array(t, dtype=int).ravel() for t in labels.values()])
    ids = np.abs(signs)
    signs = np.sign(signs)
    freq = np.maximum(1, np.bincount(ids, minlength=count + 1))

    def signed(X):
        return np.bincount(ids, weights=X * signs, minlength=count + 1) / freq

    def residual(X):
        return X - signs * signed(X)[ids]

    identity = np.concatenate([np.eye(n).ravel() for n in sizes])
    J = np.concatenate([np.full(len(t) ** 2, int(r == 1)) for r, t in labels.items()])
    offsets = np.cumsum([0] + [n * n for n in sizes])
    pieces = []
    shifts = []
    for i, (r, t) in enumerate(labels.items()):
        n = len(t)
        P = np.eye(n) - (0 if r == 1 else 1 / n)
        pieces.append((slice(offsets[i], offsets[i + 1]), n, P, np.eye(n) - P))
        middle = sorted(x for x in order if (x - r) % p in logs)
        shifts.extend(logs[(1 - r * pow(x, -1, p)) % p] for x in middle)
    assert sorted(shifts) == list(range(1, h))

    # Additional nonnegative weights in the Fourier basis give diagonal
    # directions 1 - cos(k theta). The signed-orbit subspace is free.
    frequencies = np.arange(1, h // 2 + 1)
    base = identity - J * (3 - 3 / h + 0.002) / 4
    directions = np.tile(-0.75 * J, (len(frequencies), 1))
    directions[:, identity != 0] += 1 - np.cos((2 * np.pi / h) * np.outer(frequencies, shifts))
    directions /= 10
    R = np.array([residual(v) for v in directions])
    inverse = np.linalg.inv(R @ R.T + np.eye(len(R)))

    x = base.copy()
    w = np.zeros(len(R))
    for iteration in range(400):
        # Douglas-Rachford on the affine space and the PSD / weight cones.
        weights = inverse @ (R @ (x - base) + w)
        adjustment = x - base - weights @ directions
        correction = signs * signed(adjustment)[ids]
        y = base + weights @ directions + correction
        z = 2 * y - x
        w += np.maximum(2 * weights - w, 0) - weights
        for sl, n, P, complement in pieces:
            M = z[sl].reshape(n, n)
            val, V = np.linalg.eigh(P @ M @ P + complement)
            low = val < 0.001
            z[sl] += ((V[:, low] * (0.001 - val[low])) @ V[:, low].T).ravel()
        x += z - y
        if iteration % 5:
            continue
        positive = np.maximum(weights, 0)
        candidate = base + positive @ directions + correction
        if (
            min(
                np.linalg.eigvalsh(P @ candidate[sl].reshape(n, n) @ P + complement)[0]
                for sl, n, P, complement in pieces
            )
            <= 1e-4
        ):
            continue

        # The autocorrelations are encoded by one integer sequence.
        mass = positive / 10
        spectrum = np.ones(h)
        spectrum[0] = 0
        spectrum[frequencies] += h * mass / 2
        spectrum[-frequencies] += h * mass / 2
        u = np.rint(10**5 * np.fft.ifft(np.sqrt(spectrum)).real).astype(int).tolist()
        norm = sum(x * x for x in u)
        penalty = round(0.75015 * norm)
        factor = norm / (1 - 1 / h + sum(mass))
        coeff = np.rint(factor * signed(correction)[1:]).astype(int).tolist()
        verify(p, e, penalty, u, coeff)
        return [p, e, penalty, u, coeff]
    raise RuntimeError("No certificate found")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    target = parser.parse_args().output
    result = search()
    with target.open("x") as f:
        json.dump(result, f)
        print(file=f)
