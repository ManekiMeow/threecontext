"""Optional search for the integer shared-triangle certificates.

Requires NumPy and SciPy. Pass a new output file as the sole argument.
Repeated solves can return different separating vectors. The exact
multiplier_triples.verify routine checks every result before writing it.
"""
import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from multiplier_triples import verify


def blocks(path):
    data = path if isinstance(path, dict) else json.loads(path.read_text())
    p, e = data["p"], data["e"]
    h = (p - 1) // e
    r = next(i for i in range(2, p) if len({pow(i, j, p) for j in range(p - 1)}) == p - 1)
    group = [pow(r, e * j, p) for j in range(h)]
    sets = {}
    for key, s in data["sets"].items():
        a, b = map(int, key)
        sets[a, b] = set(x % p for x in s)
        sets[b, a] = set(-x % p for x in s)
    indices = {ab: {min(s) * x % p: j for j, x in enumerate(group)} for ab, s in sets.items()}
    for ab, s in sets.items():
        assert len(s) == h and set(indices[ab]) == s and 0 not in s

    # For each triangle orbit, determine the offset of its edge at
    # each of the three roots, measured in the cyclic multiplier group.
    orbits, groups = [], []
    for tri in combinations(range(4), 3):
        a, b, c = tri
        x = min(sets[a, b])
        start = len(orbits)
        for z in sorted(sets[a, c]):
            if (z - x) % p not in sets[b, c]:
                continue
            pos = {a: 0, b: x, c: z}
            shifts = {}
            for i in tri:
                j, k = sorted(set(tri) - {i})
                t = indices[i, k][(pos[k] - pos[i]) % p]
                s = indices[i, j][(pos[j] - pos[i]) % p]
                shifts[i] = (t - s) % h
            orbits.append((tri, shifts))
        groups.append(list(range(start, len(orbits))))

    # Fourier transform each local matrix. The constant mode is the
    # all-ones matrix. Conjugate frequencies have the same eigenvalues.
    freq = np.arange(1, h // 2 + 1)
    F = np.zeros((4, len(freq), 3, 3, len(orbits)), dtype=complex)
    for i, (tri, shifts) in enumerate(orbits):
        for a in tri:
            j, k = sorted(set(tri) - {a})
            u, v = j - int(j > a), k - int(k > a)
            F[a, :, u, v, i] = np.exp(2j * np.pi * freq * shifts[a] / h)
            F[a, :, v, u, i] = F[a, :, u, v, i].conj()
    return h, groups, F.reshape(-1, 3, 3, len(orbits))


def separate(groups, F, rounds=25):
    # Maximize the minimum eigenvalue on nonconstant frequencies by
    # adding violated eigenvector inequalities to a linear program.
    n = F.shape[-1]
    A = np.zeros((len(groups), n + 1))
    for row, indices in enumerate(groups):
        A[row, indices] = 1
    v = np.array([1 / len(g) for g in groups for _ in g])
    inequalities = []
    tests = []
    upper = 1
    for _ in range(rounds):
        matrices = np.eye(3) + np.einsum("ijkl,l->ijk", F, v)
        eigenvalues, eigenvectors = np.linalg.eigh(matrices)
        if np.min(eigenvalues) >= 1e-6:
            return []
        idx = np.where(eigenvalues[:, 0] < min(upper, 0.2))[0]
        W = eigenvectors[idx, :, 0]
        cuts = -np.einsum("ij,ijkl,ik->il", W.conj(), F[idx], W).real
        inequalities.extend(np.c_[cuts, np.ones(len(idx))])
        tests.extend(zip(idx, W))
        result = linprog(-np.eye(n + 1)[-1], inequalities, np.ones(len(inequalities)),
                         A, np.ones(len(groups)), bounds=[(-1, 1)] * n + [(None, None)])
        if not result.success:
            raise RuntimeError(result.message)
        v, upper = result.x[:-1], result.x[-1]
        if upper <= -1e-6:
            return [(i, u, z) for (i, u), z in zip(tests, -result.ineqlin.marginals)
                    if z > 1e-10]
    return []


def encode(h, dual):
    # A real Fourier wave obeys x[n+2] = 2 cos(omega) x[n+1] - x[n].
    # Round this recurrence to generate short integer tests.
    rows = []
    for i, vector, weight in dual:
        a, k = divmod(int(i), h // 2)
        k += 1
        scale = np.sqrt(weight / h * (1 if k * 2 == h else 2))
        seeds = (vector[:, None] * np.exp(2j * np.pi * k * np.arange(2) / h)).real
        factor = round(float(2 * np.cos(2 * np.pi * k / h)) * 10**12)
        rows.append([a, factor] + [round(float(x * scale * 10**10)) for x in seeds.ravel()])
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    target = parser.parse_args().output
    root = Path(__file__).parent
    names = [s for s in (root / "multiplier_triples.txt").read_text().splitlines()
             if s.startswith(("p", "e"))]
    with target.open("x") as f:
        for name in names:
            path = root / f"cayley4_candidate_{name}.json"
            h, groups, F = blocks(path)
            rows = encode(h, separate(groups, F))
            verify(path, rows)
            print(name, file=f)
            for row in rows:
                print(*row, file=f)
