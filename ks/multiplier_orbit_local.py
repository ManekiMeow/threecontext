"""Optional NumPy search for local obstructions in multiplier graph families.

Usage: python multiplier_orbit_local.py census.txt tests.txt remaining.txt
The third file lists rows for which no certificate was found. Only integer
verification by multiplier_census.local_check is conclusive.
"""

from functools import lru_cache
from itertools import combinations
from pathlib import Path
import argparse

import numpy as np
from multiplier_census import orbit_matrix, local_check


@lru_cache(maxsize=32)
def classes(e, p, g):
    labels = np.zeros(p, dtype=int)
    labels[0] = 1 << e
    for i in range(p - 1):
        labels[pow(g, i, p)] = 1 << (i % e)
    return labels


def part_masks(row):
    e, p, _, *masks = row
    t = ((p - 1) // 2) % e
    nonzero = (1 << e) - 1
    matrix = np.zeros((4, 4), dtype=int)
    for (a, b), mask in zip(combinations(range(4), 2), masks):
        matrix[a, b] = mask
        matrix[b, a] = (mask & (1 << e)) | ((mask << t) & nonzero) | ((mask & nonzero) >> (e - t))
    return matrix


def blocks(row, part):
    e, p, g = row[:3]
    cls = classes(e, p, g)
    h = (p - 1) // e
    masks = part_masks(row)
    # List cyclic orbits first, then any fixed vertices at offset zero.
    orbits = [(b, i) for b in range(4) for i in range(e) if (masks[part, b] >> i) & 1]
    free = len(orbits)
    orbits.extend((b, e) for b in range(4) if (masks[part, b] >> e) & 1)
    n = len(orbits)
    parts = np.array([b for b, _ in orbits])
    labels = np.array([[pow(g, i + e * t, p) if i < e else 0 for t in range(h)] for _, i in orbits])
    delta = (labels.T[:, None, :] - labels[:, 0, None]) % p
    adj = ((masks[parts[:, None], parts] & cls[delta]) != 0).astype(float)
    # Each free-free block is encoded by its first row. Coupling to
    # a fixed point lives only at frequency zero, with factor sqrt(h).
    factor = np.ones((n, n))
    if free < n:
        factor[:free, free:] = factor[free:, :free] = np.sqrt(h)
        adj[1:, free:, :] = 0
        adj[1:, :, free:] = 0
        adj[0] *= factor
    idx = sorted(
        (parts[i], labels[i, j], i, j) for i in range(n) for j in range(h if i < free else 1)
    )
    return h, n, free, adj, factor, idx


def fourier(x, free):
    q = np.fft.rfft(x, axis=0)
    # Pad the nonzero frequencies with a positive identity block.
    if free < x.shape[1]:
        q[1:, free:, :] = 0
        q[1:, :, free:] = 0
        q[1:, free:, free:] = np.eye(x.shape[1] - free)
    return q


def positive_projection(x, free):
    w, U = np.linalg.eigh(fourier(x, free))
    q = (U * np.maximum(w[:, None, :], 0)) @ U.conj().transpose(0, 2, 1)
    y = np.fft.irfft(q, n=x.shape[0], axis=0)
    if free < x.shape[1]:
        y[1:, free:, :] = 0
        y[1:, :, free:] = 0
        y[0, free:, :] = q[0, free:, :].real
        y[0, :, free:] = q[0, :, free:].real
    return y


def search(row, part, rounds, scale=10**8):
    h, k, free, adj, factor, idx = blocks(row, part)
    mask = adj != 0
    mask[0] |= np.eye(k, dtype=bool)
    fixed = (-0.5 - 1 / scale) * adj
    fixed[0] += np.eye(k)
    x = fixed.copy()
    for i in range(rounds):
        v = np.where(mask, fixed, x)
        if i % 10 == 0 or i == rounds - 1:
            ints = np.rint(v * scale)
            ints[0] = np.rint((v[0] / factor) * scale)
            rounded = ints.copy()
            rounded[0] *= factor
            if np.linalg.eigvalsh(fourier(rounded, free)).min() > 0.125:
                _, entries = orbit_matrix(row, part)
                vals = [part, scale, -scale // 2 - 1]
                for u, w in entries:
                    a, t = idx[u][2:]
                    b, r = idx[w][2:]
                    offset = (r - t) % h if max(a, b) < free else 0
                    vals.append(int(ints[offset, a, b]))
                return vals
        x += positive_projection(2 * v - x, free) - v
    return None


def main(census, tests, remaining, skip, rounds, check):
    done = set()
    for path in skip:
        for line in path.read_text().splitlines():
            done.add(tuple(map(int, line.split()[:9])))
    with tests.open("x") as success, remaining.open("x") as failure:
        for line in census.read_text().splitlines():
            row = tuple(map(int, line.split()))
            if row in done:
                continue
            e, p, _, *masks = row
            h = (p - 1) // e
            degree = [0] * 4
            for (i, j), m in zip(combinations(range(4), 2), masks):
                d = (m % (1 << e)).bit_count() * h + (m >> e)
                degree[i] += d
                degree[j] += d
            for part in sorted(range(4), key=degree.__getitem__):
                values = search(row, part, rounds)
                if values:
                    if check:
                        local_check(row, values)
                    print(*row, *values, file=success)
                    break
            else:
                print(*row, file=failure)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("census", type=Path)
    parser.add_argument("tests", type=Path)
    parser.add_argument("remaining", type=Path)
    parser.add_argument("--skip", nargs="*", default=[], type=Path)
    parser.add_argument("--rounds", default=80, type=int)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    main(**vars(args))
