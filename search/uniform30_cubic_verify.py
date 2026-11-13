"""Check complete cubic-pair coverage, graph bindings and exact exclusions.

Default: reconstruct every CNF and verify every exact learned cut, binding
the formula to its recorded independent SAT-proof audit. --replay reruns
SAT/DRAT for every non-twin case, and can take substantially longer.
"""
import argparse
from collections import Counter
from fractions import Fraction
import gzip
import hashlib
import itertools
import json
from pathlib import Path

import networkx as nx
from overnight30_fast_dual import require
from uniform30_verify import verify


def check(folder, drat=None, replay=False):
    manifest = json.loads((folder/'manifest.json').read_text())
    require(manifest['format'] == 'uniform30-cubic-exclusion-v1', 'unknown manifest format')
    raw = (folder/'cubic_pairs.g6').read_bytes()
    require(hashlib.sha256(raw).hexdigest() == manifest['catalog_sha256'], 'catalog hash differs')
    lines = raw.splitlines()
    require(len(lines) == len(set(lines)) == manifest['catalog_count'], 'catalog count or duplicates')
    require(set(manifest['records']) == {str(i) for i in range(len(lines))}, 'incomplete coverage')
    counts = Counter(); bounds=[]
    for index,line in enumerate(lines):
        graph = nx.from_graph6_bytes(line)
        require(set(graph) == set(range(20)), 'wrong graph order')
        require(all(d == 3 for _,d in graph.degree()), 'noncubic pair')
        require(all(u < 10 <= v for u,v in graph.edges()), 'incorrect bipartition')
        record = manifest['records'][str(index)]
        if record['kind'] == 'twins':
            u,v = record['vertices']
            require(0 <= u < v < 20 and u//10 == v//10 and set(graph[u]) == set(graph[v]), 'bad twin witness')
            counts['twins'] += 1
            continue
        require(record['kind'] == 'unsat', 'unresolved catalog entry')
        relative = Path(record['folder'])
        require(not relative.is_absolute() and '..' not in relative.parts, 'invalid case path')
        case = folder/relative
        summary = json.loads((case/'summary.json').read_text())
        require(summary['ab_edges'] == sorted(list(e) for e in graph.edges()), 'case proves another pair')
        require(summary['solver_unsat'] and not summary['pending'], 'case not exhausted')
        report = verify(case, drat, regenerate=replay, audit_only=not replay, write_audit=False)
        verified_key = 'independent_unsat_verified' if replay else 'recorded_independent_unsat_verified'
        require(report[verified_key], 'no independent UNSAT audit')
        require(report['dimension19_cuts'] == 0, 'dimension-specific cut prevents all-dimensions conclusion')
        counts['unsat'] += 1
        counts['cuts'] += report['cuts_verified']
        for r in json.loads(gzip.decompress((case/'cuts.json.gz').read_bytes())):
            counts[r['witness']['kind']] += 1
        bounds.extend(Fraction(b) for b in report['exact_theta_bounds'])
    result={'catalog_count':len(lines),'counts':dict(counts),
            'largest_exact_theta_bound':str(max(bounds)),
            'full_trace_replay':replay,
            'scope':'uniform thirty-event realizations with a cubic actual pair support; all dimensions; complex weights'}
    require(result['counts'] == manifest['counts'], 'manifest counts differ')
    profiles = json.loads((Path(__file__).parent/'uniform30_pilot/degree_profiles.json').read_text())
    removed = 0
    for triple in profiles['profiles']:
        for k,l in itertools.combinations(range(3),2):
            first = [j for j in range(3) if j != k].index(l)
            second = [j for j in range(3) if j != l].index(k)
            if all(n == 0 or t[first] == 3 for n,t in zip(triple[k],profiles['types'])) and all(
                    n == 0 or t[second] == 3 for n,t in zip(triple[l],profiles['types'])):
                removed += 1; break
    require(removed == manifest['profiles_with_cubic_pair'] and
            len(profiles['profiles'])-removed == manifest['remaining_degree_profile_classes'], 'profile consequences differ')
    result['degree_profile_classes_removed'] = removed
    print(json.dumps(result,indent=2))
    return result


if __name__ == '__main__':
    if not __debug__: raise RuntimeError('Do not use python -O')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path); parser.add_argument('--drat',type=Path)
    parser.add_argument('--replay',action='store_true')
    args=parser.parse_args()
    if args.replay and args.drat is None: parser.error('--replay requires --drat')
    check(args.folder,args.drat,args.replay)
