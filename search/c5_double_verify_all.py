"""Rebuild every coverage stage and replay the C5-double proof archive.

Requires a C++17 compiler and NumPy, but no SDP solver. Run without Python -O.
"""
import argparse
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent.parent


def run(*args, stdout=None, stderr=None):
    result = subprocess.run([str(a) for a in args], cwd=ROOT, check=True,
                            stdout=stdout or subprocess.PIPE, stderr=stderr, text=True)
    if stdout is None and result.stdout:
        print(result.stdout.strip(), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', nargs='?', type=Path,
                        default=ROOT/'search/c5_double_classification/2026-11-12')
    args = parser.parse_args()
    folder = args.directory.resolve()
    with tempfile.TemporaryDirectory(prefix='c5-audit-') as temporary:
        tmp = Path(temporary)
        print('Rebuilding the complete quotient census', flush=True)
        run('c++', '-O3', '-std=c++17', ROOT/'search/c5_double_census.cpp', '-o', tmp/'census')
        with (tmp/'quotients.txt').open('w') as out, (tmp/'counts.json').open('w') as err:
            run(tmp/'census', stdout=out, stderr=err)
        assert (tmp/'quotients.txt').read_bytes() == gzip.decompress((folder/'quotients.txt.gz').read_bytes())
        assert json.loads((tmp/'counts.json').read_text()) == json.loads((folder/'counts.json').read_text())
        run(sys.executable, ROOT/'search/c5_double_census_audit.py', tmp/'quotients.txt')
        print('Replaying exact quotient exclusions', flush=True)
        run(sys.executable, ROOT/'search/c5_double_census.py', tmp/'quotients.txt',
            '--counts', tmp/'counts.json', '--output', tmp/'census.json')
        assert json.loads((tmp/'census.json').read_text()) == json.loads((folder/'census.json').read_text())
        run(sys.executable, ROOT/'search/c5_double_refine.py', tmp/'census.json', folder/'refinement.json.gz', '--verify')
        refinement = json.loads(gzip.decompress((folder/'refinement.json.gz').read_bytes()))
        unresolved = refinement['unresolved']
        (tmp/'unresolved.txt').write_text('\n'.join(unresolved)+'\n')
        print('Rebuilding complete phase coverage in C++ and Python', flush=True)
        run('c++', '-O3', '-std=c++17', ROOT/'search/c5_double_phase_census.cpp', '-o', tmp/'phases')
        with (tmp/'unresolved.txt').open() as src, (tmp/'counts.jsonl').open('w') as out:
            subprocess.run([str(tmp/'phases')], stdin=src, stdout=out, check=True)
        assert (tmp/'counts.jsonl').read_bytes() == (folder/'phase_counts.jsonl').read_bytes()
        counts = [json.loads(s) for s in (tmp/'counts.jsonl').read_text().splitlines()]
        assert [row['key'] for row in counts] == unresolved
        run(sys.executable, ROOT/'search/c5_double_complete.py', 'enumerate',
            tmp/'counts.jsonl', tmp/'phases.json.gz')
        assert gzip.decompress((tmp/'phases.json.gz').read_bytes()) == gzip.decompress((folder/'phase_representatives.json.gz').read_bytes())
        print('Replaying all graph-bound certificates with both verifiers', flush=True)
        run(sys.executable, ROOT/'search/c5_double_complete.py', 'verify',
            tmp/'phases.json.gz', folder/'phase_proofs')
        run(sys.executable, ROOT/'search/c5_double_proof_audit.py',
            tmp/'phases.json.gz', folder/'phase_proofs/proofs')
    print('All coverage stages and exact certificates verified.', flush=True)


if __name__ == '__main__':
    main()
