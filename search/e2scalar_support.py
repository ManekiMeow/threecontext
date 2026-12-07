"""Exact checks for Theorem 79 and Lemmas 80--81 (scalar-defect GHZ supports).

The exclusions are analytic. This checks their rational constants, local
tree counts and the remaining profile catalog; it does not enumerate all
support graphs or assert that a surviving profile is realizable.
"""
from fractions import Fraction as F
import gzip
import itertools
import json
from pathlib import Path


def profile_classes():
    source = json.loads((Path(__file__).parent/'uniform30_pilot/degree_profiles.json').read_text())
    result = {}
    for index,triple in enumerate(source['profiles']):
        if any(p[0] or p[3] or p[5] for p in triple): continue
        excess = []
        for k,l in itertools.combinations(range(3),2):
            coordinate = [j for j in range(3) if j != k].index(l)
            total = sum(n*t[coordinate] for n,t in zip(triple[k],source['types']))
            excess.append(total-30)
        if min(excess) == 0: continue  # Theorem 77; all degrees are now 3 or 4.
        key = tuple(sorted(excess))
        assert key not in result
        result[key] = index
    return result


def oriented_missing(edges):
    """A witness against Lemma 80, or None; passing is not realizability."""
    adj = [set() for _ in range(30)]
    for u,v in edges: adj[u].add(v); adj[v].add(u)
    for k in range(3):
        l,m = (k+1)%3,(k+2)%3
        for a in range(10*k,10*k+10):
            reached = {d for b in adj[a] if b//10 == l
                       for c in adj[b] if c//10 == m
                       for d in adj[c] if d//10 == k}
            for other in range(10*k,10*k+10):
                if other != a and other not in reached:
                    return {'start':a,'end':other,'context_order':[k,l,m,k]}
    return None


def cover_obstruction(edges):
    """A graph witness against Lemma 81, or None; ignores unknown weights."""
    adj = [set() for _ in range(30)]
    for u,v in edges: adj[u].add(v); adj[v].add(u)
    partners = {}
    for u,v in itertools.combinations(range(30),2):
        if v in adj[u] or adj[u]&adj[v]: continue
        if u//10 == v//10:
            return {'kind':'same_context_uncovered','pair':[u,v]}
        for x,y in ((u,v),(v,u)):
            if any(sum(z//10 == k for z in adj[x]) != 3 for k in range(3) if k != x//10):
                return {'kind':'non33_uncovered','pair':[u,v],'vertex':x}
            if x in partners:
                return {'kind':'multiple_uncovered','vertex':x,'partners':[partners[x],y]}
            partners[x] = y
    return None


def archive_check():
    counts = {}
    root = Path(__file__).parent/'uniform30_cubic_results/cases'
    for path in root.glob('*/cuts.json.gz'):
        for record in json.loads(gzip.decompress(path.read_bytes())):
            if 'certificate' not in record: continue
            obstruction = cover_obstruction(record['certificate']['edges'])
            assert obstruction is not None
            kind = obstruction['kind']; counts[kind] = counts.get(kind,0)+1
    assert counts == {'same_context_uncovered':275}
    return counts


def verify():
    # A degree-three endpoint row would use three roots of z^2-z+1/6.
    # Summing them to one would require (2m-3)^2=3, m=0,1,2,3.
    assert all((2*m-3)**2 != 3 for m in range(4))
    assert F(2,3)**2 + (1-F(2,3))**2/2 == F(1,2)
    assert F(1,18)/F(2,3) == F(1,12)
    # A-special block and the induced four-column incidence graph.
    assert 2*F(1,6)+F(4,9) == F(7,9)
    assert F(1,6)**2*F(4,9) == F(1,81)
    assert (1-F(1,6))/10 == F(1,12)
    assert F(1,12)/F(1,4) == F(1,3)
    components = [(r,c) for r in range(1,10) for c in range(1,5)
                  if F(r,3) == F(3*c,4)]
    assert components == [(9,4)]
    assert 9+4-1 == 4*(4-1) == 12
    assert 12-9 == 3  # Three double-neighbour rows after triple rows are excluded.
    trees = 0
    for edges in itertools.combinations(list(itertools.combinations(range(4),2)),3):
        reached = {0}
        for _ in range(4):
            for u,v in edges:
                if u in reached or v in reached: reached.update((u,v))
        if len(reached) != 4: continue
        trees += 1
        degree = [0]*4
        for edge in edges:
            for u in set(range(4))-set(edge): degree[u] += 2
        assert all(d%2 == 0 for d in degree) and degree != [3]*4
    assert trees == 16
    # Normal triple-transfer matrix: AM-GM bounds the imaginary eigenvalues.
    k_squared = F(7,27)**3-F(1,81)
    assert k_squared == F(100,19683) < F(1,81)
    # Lemma 81: frame budget, reflected reduced vectors and the 8-by-3 tree obstruction.
    assert F(5,3)*F(1,40) == F(1,24) < 2*F(3,20)**2
    assert 6*F(3,20) == F(9,10)
    assert (F(1,10)+F(9,10))/3 == F(1,3)
    assert (1-F(1,4)+F(1,12))/10 == F(1,12)
    assert F(1,12)/F(1,3) == F(1,4)
    components_81 = [(r,c) for r in range(1,9) for c in range(1,4) if F(r,4) == F(2*c,3)]
    assert components_81 == [(8,3)]
    assert 8+3-1 == 10 > 3*(4-1) == 9
    profiles = profile_classes()
    direct = {(a,b,c) for a in range(1,11) for b in range(a,11) for c in range(b,11) if b+c <= 10}
    assert set(profiles) == direct and len(profiles) == 55
    control = json.loads((Path(__file__).parent/'uniform30_pilot/combinatorial_control.json').read_text())
    assert oriented_missing(control['edges']) is None
    assert oriented_missing([]) is not None
    assert cover_obstruction(control['edges'])['kind'] == 'same_context_uncovered'
    return {'scope':'E squared scalar on the reduced event span; arbitrary complex weights',
            'degree_three_pair_row_norm_squared_strictly_below':'1/2',
            'saturated_44_events_excluded':True,
            'local_component_sizes':components,
            'labelled_four_vertex_trees_checked':trees,
            'triple_transfer_imaginary_squared_norm_bound':str(k_squared),
            'oriented_three_paths_required':True,
            'pair_neighbourhoods_form_antichains':True,
            'same_context_pairs_must_share_a_neighbour':True,
            'uncovered_pairs_form_a_cross_context_matching_of_flat33_events':True,
            'remaining_necessary_degree_profiles':len(profiles),
            'edge_excess_triples':sorted(profiles),
            'profiles_are_not_support_graphs':True}


if __name__ == '__main__':
    if not __debug__: raise RuntimeError('Do not use python -O')
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-archive',action='store_true')
    args=parser.parse_args(); result=verify()
    if args.check_archive: result['archived_scalar_support_obstructions']=archive_check()
    print(json.dumps(result,indent=2))
