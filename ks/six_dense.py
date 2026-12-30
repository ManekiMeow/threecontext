"""Four orthonormal bases in dimension six, all cross supports >= 4.

Usage: python ks/six_dense.py 222 --proof-dir /tmp/proofs
       python ks/six_dense.py 2211 --proof-dir /tmp/proofs
Check each DIMACS file and binary proof with drat-trim. Requires python-sat.
Only an UNSAT verdict is conclusive. The clauses are necessary conditions.
"""

import argparse
from itertools import combinations, permutations, product
from pathlib import Path
import shutil
import time

import pysolvers
from pysat.formula import IDPool
from pysat.solvers import Cadical195


def encode(case):
    d = 6
    vertices = range(4 * d)
    bases = [list(range(i * d, (i + 1) * d)) for i in range(4)]
    sizes = {"222": [2, 2, 2, 0], "2211": [2, 2, 1, 1]}[case]
    transversal = [b[-1] for b in bases]
    anchor = [v for k, b in enumerate(bases) for v in b[: sizes[k]]]

    pool = IDPool()
    one = pool.id("true")
    clauses = [[one]]
    units = {one}

    def add(literals):
        if any(x in units for x in literals):
            return
        clause = [x for x in literals if -x not in units]
        clauses.append(clause)
        if len(clause) == 1:
            units.add(clause[0])

    def conjunction(literals):
        if any(-x in units for x in literals):
            return -one
        literals = [x for x in literals if x not in units]
        if not literals:
            return one
        if len(literals) == 1:
            return literals[0]
        v = pool.id()
        for x in literals:
            add([-v, x])
        add([v] + [-x for x in literals])
        return v

    # o[x][y] means orthogonal, only queried on distinct vertices.
    o = [
        [one if a // d == b // d else pool.id((min(a, b), max(a, b))) for a in vertices]
        for b in vertices
    ]
    for a, b in combinations(anchor, 2):
        add([o[a][b]])
    for a, b in combinations(transversal, 2):
        add([-o[a][b]])
    for a in vertices:
        for B in bases:
            if a not in B:
                for triple in combinations(B, 3):
                    add([-o[a][b] for b in triple])
    for a in vertices:
        for B in bases:
            if a not in B and sum(o[a][b] in units for b in B) == 2:
                for b in B:
                    if o[a][b] not in units:
                        add([-o[a][b]])

    # An inner product expanded through a basis cannot have empty
    # support if it is nonzero, or exactly one summand if it is zero.
    for D in bases + [anchor]:
        for a, b in combinations([x for x in vertices if x not in D], 2):
            common = [conjunction([-o[a][z], -o[b][z]]) for z in D]
            add([o[a][b]] + common)
            for j, c in enumerate(common):
                add([-o[a][b], -c] + common[:j] + common[j + 1 :])
    for x in vertices:
        if x not in anchor:
            for a in anchor:
                add([-o[x][y] for y in anchor if y != a])

    # In d=6 every ray lies on a transversal K4, by Corollary 1.17.
    transversals = {
        t: conjunction([-o[x][y] for x, y in combinations(t, 2)]) for t in product(*bases)
    }
    transversals = {t: v for t, v in transversals.items() if -v not in units}
    for a in vertices:
        add([v for t, v in transversals.items() if a in t])

    def lex_leader(perm):
        # A lexicographically least labelling satisfies every such comparison.
        equal_so_far = one
        for a, b in combinations(vertices, 2):
            left, right = o[a][b], o[perm[a]][perm[b]]
            if left == right:
                continue
            add([-equal_so_far, -left, right])
            u = pool.id()
            add([-equal_so_far, left, right, u])
            add([-equal_so_far, -left, -right, u])
            equal_so_far = u

    for k, B in enumerate(bases):
        for cell in (B[: sizes[k]], B[sizes[k] : -1]):
            for a, b in combinations(cell, 2):
                sw = list(vertices)
                sw[a], sw[b] = b, a
                lex_leader(sw)
    for perm in permutations(range(4)):
        if list(perm) != list(range(4)) and all(sizes[perm[i]] == sizes[i] for i in range(4)):
            lex_leader([perm[r // d] * d + r % d for r in vertices])

    # A mixed basis has at most two vertices per cover. A two-piece
    # basis cannot block a K4 (Lemma 5.5). In the second case there is
    # no 222 blocker, though 222 bases that block nothing are allowed.
    forced = [{b for b in vertices if a // d != b // d and o[a][b] in units} for a in vertices]
    blockers = {}
    containing = [set() for _ in vertices]
    for D in combinations(vertices, d):
        shape = sorted((sum(x // d == i for x in D) for i in range(4)), reverse=True)
        if shape[0] > 2 or shape[2] == 0 or (case == "2211" and shape[2] == 2):
            continue
        if sum(a in D for a in anchor) == d - 1:
            continue  # unique completion
        if sum(a in D for a in transversal) >= 2:
            continue
        if any(-o[a][b] in units for a, b in combinations(D, 2)):
            continue
        if any(
            sum(y // d == i for y in set(D) | forced[x]) > 2
            for x in D
            for i in range(4)
            if i != x // d
        ):
            continue
        if any(sum(o[x][a] in units for a in D) >= 5 for x in vertices if x not in D):
            continue
        v = conjunction([o[a][b] for a, b in combinations(D, 2)])
        blockers[D] = v
        for x in D:
            containing[x].add(v)
        # An exterior ray supported on only one element of a basis
        # would coincide with that element, contrary to disjointness.
        for x in vertices:
            if x in D:
                continue
            possible = [-o[x][z] for z in D if o[x][z] not in units]
            if sum(z in units for z in possible) >= 2:
                continue
            for i in range(len(possible)):
                add([-v] + possible[:i] + possible[i + 1 :])

    available = set(blockers.values())
    assert len(available) == len(blockers)
    for t, v in transversals.items():
        add([-v] + list(available.difference(*(containing[i] for i in t))))
    return pool.top, clauses, len(blockers)


def run(case, folder):
    start = time.monotonic()
    variables, clauses, blockers = encode(case)
    print(
        f"{case}  variables={variables} clauses={len(clauses)} " f"blocker candidates={blockers}",
        flush=True,
    )
    if folder:
        folder.mkdir(parents=True, exist_ok=True)
        with (folder / f"{case}.cnf").open("x") as f:
            print("p cnf", variables, len(clauses), file=f)
            for clause in clauses:
                print(*clause, 0, file=f)
    with Cadical195(with_proof=bool(folder)) as solver:
        solver.append_formula(clauses)
        sat = solver.solve()
        print(
            case,
            "SAT" if sat else "UNSAT",
            solver.accum_stats(),
            f"{time.monotonic() - start:.1f} s",
            flush=True,
        )
        if folder and not sat:
            # Copy the raw proof without materializing the text in RAM.
            pysolvers.flushpr(solver.prfp)
            solver.prfile.seek(0)
            with (folder / f"{case}.drat").open("xb") as f:
                shutil.copyfileobj(solver.prfile, f)
    return sat


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["222", "2211"])
    parser.add_argument("--proof-dir", type=Path)
    args = parser.parse_args()
    run(args.case, args.proof_dir)
