"""Exact checks for applications/scaling.md. Run from any working directory."""

from itertools import product
from math import prod
from pathlib import Path
import sys

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from H33.h33 import N_EVENTS, graph


def event_gram():
    _, adjacency, _ = graph()
    n = len(adjacency)

    def overlap(i, j):
        if i == j:
            return 1
        if not adjacency[i, j]:
            return 0
        return 1 / sp.sqrt(12) if min(i, j) < N_EVENTS[0] else sp.Rational(1, 2)

    return sp.Matrix(n, n, overlap)


def check_planes(gram, contexts):
    rays = sp.eye(gram.rows)
    ident = sp.eye(2)
    z = sp.diag(1, -1)
    x = sp.Matrix([[0, 1], [1, 0]])
    root3 = sp.sqrt(3)

    def check_reflection(plane, kept, target):
        directions = rays[:, list(kept)]
        reflected = 2 * directions * (directions.T * gram * plane) - plane
        # Event coefficients are redundant. Equal inner products with every
        # spanning ray certify equality of the physical vectors.
        assert (gram * (reflected - plane * target)).applyfunc(sp.simplify).is_zero_matrix

    _, lines_b, lines_c = contexts
    trines = (z, (-z + root3 * x) / 2, (-z - root3 * x) / 2)
    contrasts = (sp.Matrix([1, -1, 0]) / sp.sqrt(2), sp.Matrix([1, 1, -2]) / sp.sqrt(6))
    planes = []
    for offset in range(0, len(lines_b), 3):
        for contrast in contrasts:
            b = rays[:, list(lines_b[offset:offset + 3])] * contrast
            c = rays[:, list(lines_c[offset:offset + 3])] * contrast
            plane = (b + c).row_join((b - c) / root3)
            for context, observable in zip(contexts, trines):
                check_reflection(plane, context, observable)
            planes.append(plane)
    columns = sp.Matrix.hstack(*planes)
    assert (columns.T * gram * columns).applyfunc(sp.simplify) == sp.eye(16)

    plus_y = sp.Matrix([1, sp.I]) / sp.sqrt(2)
    omega = (-1 + sp.I * root3) / 2
    for label, observable in enumerate(trines):
        assert (observable * plus_y - omega**label * plus_y.conjugate()).applyfunc(sp.simplify).is_zero_matrix

    u = rays[:, lines_b[0]]
    partners = lines_c[1:3]
    plane = u.row_join(rays[:, partners[0]] + rays[:, partners[1]] - u)
    assert plane.T * gram * plane == ident
    check_reflection(plane, [lines_b[0]], z)
    check_reflection(plane, partners, x)
    # In this real coordinate basis the two measured logical axes X_L,Y_L
    # are the displayed z,x matrices, respectively.
    assert z * x + x * z == sp.zeros(2)
    logical_z = -sp.I * z * x
    phase = ((ident + logical_z) + sp.I * (ident - logical_z)) / 2
    assert (phase.H * z * phase).applyfunc(sp.simplify) == -x


def check_game():
    # Three residue coefficients in each Bell functional, divided by their
    # common factor. This lets the exhaustive search use integer arithmetic.
    responses = list(product((-1, 1), repeat=3))
    for residues, scale, quantum_win in (
        ((2, -1, -1), sp.Rational(1, 2), sp.Rational(7, 8)),
        ((1, -1, 0), sp.sqrt(3) / 2, (2 + sp.sqrt(3)) / 4),
    ):
        kernel = sp.Matrix(3, 3, lambda i, j: scale * residues[(i+j) % 3])
        assert (kernel.T * kernel).eigenvals() == {sp.Rational(9, 4): 2, 0: 1}
        for n in (2, 3):
            questions = list(product(range(3), repeat=n))
            weights = [residues[sum(q) % 3] for q in questions]
            total = sum(map(abs, weights))
            quantum_bias = scale * sum(w**2 for w in weights) / total
            assert sp.simplify((1 + quantum_bias) / 2 - quantum_win) == 0
            best = max(
                sum(w * prod(f[t] for f, t in zip(strategy, q)) for w, q in zip(weights, questions))
                for strategy in product(responses, repeat=n)
            )
            assert sp.Rational(best, total) == sp.Rational(2, 3)**(n - 1)


def check_stored_readouts():
    for filename in ("H33.npz", "H33_alt_balanced.npz"):
        with np.load(ROOT / "H33" / filename) as data:
            state, bases = data["state"], data["bases"]
        # Orient the stored real rays by their overlap with the original GHZ ray.
        lines = bases[1:, :2]
        oriented = lines * np.sign(lines @ state)[:, :, None]
        b, c = (oriented[:, 0] - oriented[:, 1]) / np.sqrt(2)
        plus_y = ((b + c) + 1j * (b - c) / np.sqrt(3)) / np.sqrt(2)
        signs = [np.where(np.arange(len(state)) < size, 1, -1) for size in N_EVENTS]
        for shift in (0, np.pi / 6):
            # Real coefficient matrix of the two-site state up to a global phase.
            pair = np.sqrt(2) * np.real(np.exp(0.5j * shift) * np.outer(plus_y, plus_y))
            for left, right in product(range(3), repeat=2):
                joint = (bases[left] @ pair @ bases[right].T)**2
                correlation = signs[left] @ joint @ signs[right]
                expected = np.cos(shift + 2 * np.pi * (left + right) / 3)
                assert abs(joint.sum() - 1) < 1e-12
                assert abs(correlation - expected) < 1e-12


def check_grid():
    # Independent integer Fourier transform on the 2 by 2 grid. Compare its
    # support with the defining HLF relation for every diagonal and edge mask.
    edges = [(0, 1), (0, 2), (1, 3), (2, 3)]
    strings = range(16)
    for edge_mask, diagonal in product(range(16), repeat=2):
        edge_pairs = [(1 << a) | (1 << b) for j, (a, b) in enumerate(edges) if edge_mask & (1 << j)]
        q = [((diagonal & s).bit_count() + 2 * sum((s & pair) == pair for pair in edge_pairs)) % 4
             for s in strings]
        kernel = [a for a in strings if all((q[a ^ s] - q[a] - q[s]) % 4 == 0 for s in strings)]
        for z in strings:
            phase_counts = [0] * 4
            for s in strings:
                phase_counts[(q[s] + 2 * (s & z).bit_count()) % 4] += 1
            nonzero = phase_counts[0] != phase_counts[2] or phase_counts[1] != phase_counts[3]
            valid = all((q[a] - 2 * (z & a).bit_count()) % 4 == 0 for a in kernel)
            assert nonzero == valid


def check_communication(gram, contexts):
    completion = []
    for i in range(gram.rows):
        wrong_queries = [part for part in contexts if i not in part]
        completion.append(sum(1 - sum(gram[i, j]**2 for j in part) for part in wrong_queries) / 2)
    assert completion == [sp.Rational(2, 3)] * 9 + [sp.Rational(5, 8)] * 24
    assert sum(a * b for a, b in product(completion, repeat=2)) == 21**2
    assert [sp.Rational(h * (3 - h), 2) for h in (1, 2, 3)] == [1, 1, 0]
    event_sum = sum(entry**2 for entry in gram)
    assert event_sum == 57
    for k, classical_bits, qubits in [(1, 5, 5), (2, 9, 9), (3, 14, 13)]:
        assert (21**k - 1).bit_length() == classical_bits
        assert 2**(qubits - 1) < (gram.rows**2 / event_sum)**k <= 20**k <= 2**qubits


if __name__ == "__main__":
    ends = [sum(N_EVENTS[:i]) for i in range(len(N_EVENTS) + 1)]
    contexts = [range(start, stop) for start, stop in zip(ends, ends[1:])]
    gram = event_gram()
    check_planes(gram, contexts)
    print("Eight orthogonal trine planes and the anticommuting pair verified in the H33 Gram.")
    check_game()
    print("Both parity games: all 64 two-player and 512 three-player local strategies and quantum bounds verified.")
    check_stored_readouts()
    print("All two-site sign correlations reproduced in the canonical and balanced laboratory bases to 1e-12.")
    check_grid()
    print("All 256 instances on the 2 by 2 grid have exactly the required Fourier support.")
    check_communication(gram, contexts)
    print("Completion weights, two-copy product score 441, and three-copy message lengths verified.")
