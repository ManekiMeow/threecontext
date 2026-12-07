"""Positive encoding controls and rejection controls for uniform enumeration."""
import itertools
import json
from pathlib import Path
import subprocess
import tempfile

from pysat.solvers import Cadical153
from uniform30_enumeration import TYPES, profile_catalog, build as direct_build, check_structure
from uniform30_rectangles import build, graph_edges


def verify(drat):
    root = Path(__file__).parent/'uniform30_pilot'
    source = json.loads((root/'combinatorial_control.json').read_text())
    edges = sorted(tuple(e) for e in source['edges'])
    profile = [[0,10,0,0,0,0]]*3
    check_structure(profile,edges,lex=False,saturated_cover=True)
    clauses,edgevars,_ = direct_build(profile,lex=False)
    assumptions = [lit if edge in set(edges) else -lit for edge,lit in edgevars.items()]
    with Cadical153(bootstrap_with=clauses) as solver:
        assert solver.solve(assumptions=assumptions)
    ab = [e for e in edges if e[1] < 20]
    rr,clauses,_ = build(ab)
    selected=[]
    for c in range(20,30):
        neighbors={u for u,v in edges if v == c}
        selected.append(rr.index((tuple(sorted(neighbors & set(range(10)))),
                                  tuple(sorted(neighbors & set(range(10,20)))))))
    selected.sort()
    assert len(set(selected)) == 10
    with Cadical153(bootstrap_with=clauses) as solver:
        assert solver.solve(assumptions=[i+1 if i in selected else -i-1 for i in range(len(rr))])
    # Enumerate all weak compositions independently, then apply the proven
    # saturated-type restrictions. This cross-checks the catalog generator.
    profiles=[]
    for bars in itertools.combinations(range(15),5):
        endpoints=(-1,)+bars+(15,)
        p=tuple(endpoints[i+1]-endpoints[i]-1 for i in range(6))
        a,b,c,d,e,f=p
        if a*d == 0 and f*(a+d) == 0 and a+d <= 3 and f <= 1: profiles.append(p)
    catalog=profile_catalog()
    assert len(profiles) == catalog['context_profiles'] == 393
    assert catalog['labelled_triples'] == 51588 and catalog['classes'] == 8854
    assert json.loads((root/'degree_profiles.json').read_text()) == json.loads(json.dumps(catalog))
    # Check the independent proof checker accepts a contradiction and rejects
    # the same purported refutation when the formula is satisfiable.
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp); proof=path/'proof'; formula=path/'formula'
        proof.write_text('0\n')
        for cnf,good in [('p cnf 1 2\n1 0\n-1 0\n',True),('p cnf 1 1\n1 0\n',False)]:
            formula.write_text(cnf)
            result=subprocess.run([str(drat),str(formula),str(proof)],stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            assert ('s VERIFIED' in result.stdout.decode()) == good
    # Corrupt a genuine quantum certificate: its exact checker must reject it.
    import gzip
    from overnight30_fast_dual import verify_certificate
    cert=json.loads(gzip.decompress((root/'fixed_pair/cuts.json.gz').read_bytes()))[0]['certificate']
    verify_certificate(cert)
    cert['dual_numerators'][0][0] += 1
    try: verify_certificate(cert)
    except ValueError: pass
    else: raise AssertionError('corrupt dual accepted')
    print('Positive SAT fixtures, exhaustive profile counts, DRAT controls and corrupted-dual rejection passed.')


if __name__ == '__main__':
    if not __debug__: raise RuntimeError('Do not use python -O')
    import argparse
    parser=argparse.ArgumentParser(description=__doc__); parser.add_argument('--drat',type=Path,required=True)
    verify(parser.parse_args().drat)
