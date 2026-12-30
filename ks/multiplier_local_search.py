"""Optional NumPy search for strict neighbourhood certificates.

Usage: python ks/multiplier_local_search.py new_tests.txt
The integer test in multiplier_census checks the result before writing it.
"""

import argparse
from pathlib import Path
import numpy as np
from multiplier_catalog import ROOT, census, graph
from multiplier_census import signature, neighbourhood, orbit_matrix, local_check


def search(row, part, rounds):
    # Alternate reflections between the PSD cone and the affine space
    # with fixed diagonal and fixed entries on all neighbourhood edges.
    _, adjacency = neighbourhood(row, part)
    n = len(adjacency)
    scale = 10**7
    fixed = np.eye(n) - (0.5 + 1 / scale) * np.array(adjacency)
    mask = fixed != 0
    x = fixed.copy()
    for iteration in range(rounds):
        v = np.where(mask, fixed, x)
        w, U = np.linalg.eigh(2 * v - x)
        if iteration % 5 == 0:
            matrix = np.rint(scale * v)
            if np.linalg.eigvalsh(matrix)[0] > 0.2:
                _, free = orbit_matrix(row, part)
                values = [part, scale, -scale // 2 - 1] + [int(matrix[i, j]) for i, j in free]
                local_check(row, values)
                return values
        x = x + (U * np.maximum(w, 0)) @ U.T - v
    return None


def main(output):
    names = {
        path.stem[len("cayley4_candidate_") :] for path in ROOT.glob("cayley4_candidate_*.json")
    }
    names.update(census(5, "u"))
    skip = {signature(graph(name)) for name in names}
    with output.open("x") as f:
        for line in (ROOT / "multiplier_census.txt").read_text().splitlines():
            row = tuple(map(int, line.split()))
            if row in skip:
                continue
            order = sorted(range(4), key=lambda part: len(neighbourhood(row, part)[0]))
            for rounds in (250, 2500):
                for part in order:
                    values = search(row, part, rounds)
                    if values:
                        break
                if values:
                    break
            if not values:
                raise RuntimeError(f"No certificate for {row}")
            print(*row, *values, file=f)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    main(parser.parse_args().output)
