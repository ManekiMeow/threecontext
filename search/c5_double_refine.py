"""Apply existing exact quotient proofs to the complete census survivors.

Discovery uses LP; every saved exclusion is replayed by a rational verifier.
An unsuccessful LP attempt leaves the quotient unresolved.
"""
import argparse
from collections import Counter
import gzip
import json
import os
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'

from c5_double_census import matrix
from event30_quotient_saturation import derive, verify_certificate as verify_saturation
from event30_disjoint_probability import certify_quotient, verify_quotient_certificate
from event30_probability_lp import verify_certificate as verify_probability


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('census', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    rows = json.loads(args.census.read_text())['unresolved']
    if args.verify:
        data = json.loads(gzip.decompress(args.output.read_bytes()))
        seen, counts = set(), Counter()
        for row in data['proofs']:
            key, proof = row['key'], row['certificate']
            assert key in rows and key not in seen
            assert proof['quotient'] == matrix(tuple(map(int, key)))
            {'saturation': verify_saturation, 'probability': verify_probability,
             'disjoint_probability': verify_quotient_certificate}[row['kind']](proof)
            counts[row['kind']] += 1
            seen.add(key)
        assert data['unresolved'] == [key for key in rows if key not in seen]
        assert data['proof_counts'] == dict(counts)
        assert data['reviewed'] == len(rows) and data['excluded'] == len(seen)
        assert data['unresolved_count'] == len(data['unresolved'])
        print(json.dumps({'verified_quotient_proofs': len(seen), 'unresolved': len(data['unresolved'])}))
        return
    mean = json.loads((Path(__file__).parent/'overnight30_disjoint_reviews/2026-11-05T0000/disjoint_05_mean_bound.json').read_text())
    proofs, unresolved, counts = [], [], Counter()
    for i, key in enumerate(rows):
        q = matrix(tuple(map(int, key)))
        result = derive(q)
        if result['status'] == 'excluded':
            proof = result['certificate']
            verify_saturation(proof)
            kind = 'saturation'
        else:
            proof = certify_quotient(q, mean, refinements=5)
            kind = 'probability'
            if proof is not None:
                if proof['format'] == 'ghz30-disjoint-orbit-probability-farkas-v1':
                    verify_quotient_certificate(proof)
                    kind = 'disjoint_probability'
                else:
                    verify_probability(proof)
        if proof is not None:
            counts[kind] += 1
            proofs.append({'key': key, 'kind': kind, 'certificate': proof})
        else:
            unresolved.append(key)
        if (i+1) % 100 == 0:
            print(json.dumps({'reviewed': i+1, 'excluded': len(proofs), 'unresolved': len(unresolved)}), flush=True)
    payload = {'scope': 'exact exclusions within the complete necessary quotient census',
               'reviewed': len(rows), 'excluded': len(proofs), 'proof_counts': dict(counts),
               'unresolved_count': len(unresolved), 'unresolved': unresolved, 'proofs': proofs}
    args.output.write_bytes(gzip.compress(json.dumps(payload, sort_keys=True, separators=(',', ':')).encode(), mtime=0))
    print(json.dumps({k: v for k, v in payload.items() if k not in ('proofs', 'unresolved')}, indent=2))


if __name__ == '__main__':
    main()
