"""Bounded SAT feasibility probe for the 55 remaining scalar-defect profiles.

This adds Lemma 80's oriented paths to the existing necessary support CNF.
A model is only combinatorial. A timeout proves nothing. Any UNSAT claim
requires separately checking the saved DRAT trace and the mathematical CNF.
"""
import argparse
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import time

from e2scalar_support import profile_classes, oriented_missing
from uniform30_enumeration import profile_catalog, build, check_structure, PARTS


def formula(triple, scalar_cover=False):
    index = profile_classes()[triple]
    profile = profile_catalog()['profiles'][index]
    clauses, edge, top = build(profile, scalar_cover=scalar_cover)
    def e(u,v): return edge[tuple(sorted((u,v)))]
    def both(a,b):
        nonlocal top
        top += 1; z = top
        clauses.extend([[-z,a],[-z,b],[z,-a,-b]])
        return z
    def either(lits):
        nonlocal top
        top += 1; z = top
        clauses.append([-z]+lits)
        clauses.extend([[-x,z] for x in lits])
        return z
    for k in range(3):
        l,m = (k+1)%3,(k+2)%3
        h = {(a,c):either([both(e(a,b),e(b,c)) for b in PARTS[l]])
             for a in PARTS[k] for c in PARTS[m]}
        for a,d in itertools.permutations(PARTS[k],2):
            clauses.append([both(h[a,c],e(c,d)) for c in PARTS[m]])
    return index, profile, clauses, edge, top


def dimacs(clauses, variables):
    return (f'p cnf {variables} {len(clauses)}\n'+''.join(
        ' '.join(map(str,c))+' 0\n' for c in clauses)).encode()


def run(triple, output, seconds, scalar_cover=False):
    from pysat.solvers import Glucose42
    if (output/'summary.json').exists(): raise ValueError('Use a fresh output directory')
    output.mkdir(parents=True,exist_ok=True)
    index,profile,clauses,edge,top = formula(triple,scalar_cover=scalar_cover)
    cnf = dimacs(clauses,top)
    started = time.monotonic(); answer = None; iterations = 0
    report = {'excess_triple':triple,'profile_index':index,'profile':profile,
              'variables':top,'clauses':len(clauses),'seconds_budget':seconds,
              'cnf_sha256':hashlib.sha256(cnf).hexdigest(),
              'solver':'glucose42','scalar_cover':scalar_cover,'independent_unsat_verified':False}
    with Glucose42(bootstrap_with=clauses,with_proof=True) as solver:
        while time.monotonic()-started < seconds:
            solver.conf_budget(3000)
            answer = solver.solve_limited(); iterations += 1
            if answer is not None: break
        report.update(sat_status=answer,elapsed_seconds=time.monotonic()-started,solver_calls=iterations)
        if answer:
            model = set(solver.get_model())
            edges = [p for p,v in edge.items() if v in model]
            check_structure(profile,edges,saturated_cover=True,scalar_cover=scalar_cover)
            assert oriented_missing(edges) is None
            report['edges'] = edges
        elif answer is False:
            (output/'formula.cnf.gz').write_bytes(gzip.compress(cnf,compresslevel=1,mtime=0))
            (output/'proof.drat.gz').write_bytes(gzip.compress(
                ('\n'.join(solver.get_proof())+'\n').encode(),compresslevel=1,mtime=0))
    (output/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report))


if __name__ == '__main__':
    if not __debug__: raise RuntimeError('Do not use python -O')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('triple',help='sorted positive edge excesses, e.g. 1,1,1')
    parser.add_argument('output',type=Path)
    parser.add_argument('--seconds',type=float,default=30)
    parser.add_argument('--scalar-cover',action='store_true',help='add Lemma 81 global and within-context coverage')
    args = parser.parse_args()
    run(tuple(map(int,args.triple.split(','))),args.output,args.seconds,args.scalar_cover)
