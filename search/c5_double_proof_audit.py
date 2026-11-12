"""Independent, exact integer replay of the complete phase proof archive.

Does not call the discovery program, its merge test, or its dual verifier.
NumPy int64 products are exact here: conservative Python-integer bounds are
checked before every product, including subsequent row sums.
"""
import argparse
from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
import numpy as np


def edges_from_masks(masks):
    pairs = [(a, b) for a in range(6) for b in range(a+1, 6) if a//2 != b//2]
    assert len(masks) == len(pairs)
    edges = []
    for (a, b), mask in zip(pairs, masks):
        assert type(mask) is int and 0 <= mask < 32
        for i in range(5):
            for j in range(5):
                if mask & (1 << ((j-i) % 5)):
                    edges.append([5*a+i, 5*b+j])
    return sorted(edges)


def audit_dual(proof, edges):
    assert proof['format'] == 'overnight30-factor-dual-v1'
    assert proof['n'] == 30 and proof['edges'] == edges
    q, p = proof['denominator'], proof['base_upper_numerator']
    assert type(q) is int and q > 0 and type(p) is int
    rows, factors = proof['dual_numerators'], proof['factor_numerators']
    for x in (rows, factors):
        assert len(x) == 30 and all(len(r) == 30 for r in x)
        assert all(type(v) is int for r in x for v in r)
    md = max(abs(v) for r in rows for v in r)
    mf = max(abs(v) for r in factors for v in r)
    entry_bound = q*(abs(p)+md)+30*mf*mf
    assert 32*entry_bound < 2**62, 'Use big-integer arithmetic for this certificate'
    d, f = np.array(rows, dtype=np.int64), np.array(factors, dtype=np.int64)
    assert np.array_equal(d, d.T) and np.all(np.diag(d) == q)
    assert all(d[u, v] == q for u, v in edges)
    residual = q*(p*np.eye(30, dtype=np.int64)-d)-f@f.T
    diag = np.diag(residual)
    needed = np.abs(residual).sum(axis=1)-np.abs(diag)-diag
    shift = max(0, int(needed.max()))
    assert type(proof['residual_shift_numerator']) is int
    assert proof['residual_shift_numerator'] == shift
    upper = Fraction(p*q+shift, q*q)
    assert upper < 3 and str(upper) == proof['bound']
    return upper


def audit_merge(proof, edges):
    assert proof['method'] == 'same_context_merge'
    graph = proof['graph']
    assert graph == {'n': 30, 'parts': [list(range(10*k, 10*k+10)) for k in range(3)], 'edges': edges}
    u, v = proof['witness']['vertices']
    assert type(u) is int and type(v) is int and 0 <= u < v < 30 and u//10 == v//10
    a = np.zeros((30, 30), dtype=np.int64)
    for i, j in edges:
        a[i, j] = a[j, i] = 1
    cube = a@a@a  # Entries <=30^2, so exact with ample headroom.
    assert np.all(np.diag(cube) == 0) and cube[u, v] == 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('phases', type=Path)
    parser.add_argument('proofs', type=Path)
    args = parser.parse_args()
    catalog = json.loads(gzip.decompress(args.phases.read_bytes()))
    phases = [(row['key'], masks) for row in catalog for masks in row['representatives']]
    seen, counts, largest = set(), Counter(), Fraction(0)
    paths = sorted(args.proofs.glob('*.jsonl.gz')) if args.proofs.is_dir() else [args.proofs]
    assert paths
    def records():
        for path in paths:
            with gzip.open(path, 'rt') as stream:
                for line in stream:
                    yield json.loads(line)
    for row in records():
        i = row['index']
        assert type(i) is int and 0 <= i < len(phases) and i not in seen
        assert (row['key'], row['masks']) == phases[i]
        edges = edges_from_masks(row['masks'])
        if row['kind'] == 'dual':
            largest = max(largest, audit_dual(row['certificate'], edges))
        else:
            assert row['kind'] == 'merge'
            audit_merge(row['certificate'], edges)
        counts[row['kind']] += 1
        seen.add(i)
    print(json.dumps({'independently_verified': len(seen), 'total': len(phases),
                      'complete': len(seen) == len(phases), 'proof_counts': dict(counts),
                      'largest_dual_upper': str(largest)}, indent=2))
    assert len(seen) == len(phases), 'Archive is not a complete family exclusion'


if __name__ == '__main__':
    main()
