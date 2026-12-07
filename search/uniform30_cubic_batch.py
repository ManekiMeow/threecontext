"""Checkpointed cloud batch over a genbg catalog of cubic bipartite supports.

At most three concurrent solver processes; each case has a discovery budget.
Every exhausted case is independently audited before its bulky CNF/DRAT files
are omitted. They can be regenerated from the exact saved cuts. Unfinished
cases remain explicitly open. Existing completed checkpoints are preserved.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import sys
import time

import networkx as nx

ROOT = Path(__file__).resolve().parent.parent


def catalog(path):
    graphs = []
    for line in path.read_bytes().splitlines():
        graph = nx.from_graph6_bytes(line)
        assert set(graph) == set(range(20)) and nx.is_connected(graph)
        assert all(d == 3 for _,d in graph.degree())
        assert all(u < 10 <= v for u,v in graph.edges())
        twins = next(([u,v] for part in (range(10),range(10,20))
                      for u in part for v in part if u < v and set(graph[u]) == set(graph[v])), None)
        graphs.append({'edges':sorted(list(e) for e in graph.edges()), 'twins':twins})
    return graphs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('catalog', type=Path); parser.add_argument('output', type=Path)
    parser.add_argument('--drat', type=Path, required=True)
    parser.add_argument('--seconds', type=float, default=60)
    parser.add_argument('--workers', type=int, default=3, choices=(1,2,3))
    args = parser.parse_args()
    graphs = catalog(args.catalog); args.output.mkdir(parents=True,exist_ok=True)
    def run(item):
        index, graph = item
        if graph['twins'] is not None: return
        folder = args.output/str(index)
        audit = folder/'audit.json'
        if audit.exists(): return
        source = args.output/f'{index}.json'; source.write_text(json.dumps(graph)+'\n')
        if not (folder/'summary.json').exists():
            with (args.output/f'{index}.log').open('w') as log:
                proc = subprocess.run([sys.executable, str(ROOT/'search/uniform30_rectangles.py'),
                    str(source), str(folder), '--seconds',str(args.seconds)], stdout=log,stderr=subprocess.STDOUT)
            if proc.returncode: raise RuntimeError(f'case {index}: solver failed')
        with (args.output/f'{index}.audit.log').open('w') as log:
            proc = subprocess.run([sys.executable, str(ROOT/'search/uniform30_verify.py'),
                str(folder),'--drat',str(args.drat)],stdout=log,stderr=subprocess.STDOUT)
        if proc.returncode: raise RuntimeError(f'case {index}: audit failed')
        status = json.loads(audit.read_text())
        if status['independent_unsat_verified']:
            for name in ('formula.cnf.gz','unsat.drat.gz'): (folder/name).unlink()
        summary = json.loads((folder/'summary.json').read_text())
        print(json.dumps({'case':index,'verified':status['independent_unsat_verified'],
                          'seconds':summary['elapsed_seconds'],'counts':summary['counts']}),flush=True)
    started = time.monotonic()
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        list(executor.map(run, enumerate(graphs)))
    manifest = {'catalog_count':len(graphs),'twin_exclusions':sum(g['twins'] is not None for g in graphs),
                'twins':{str(i):g['twins'] for i,g in enumerate(graphs) if g['twins'] is not None},
                'cases':[i for i,g in enumerate(graphs) if g['twins'] is None],
                'seconds_budget_per_case':args.seconds,'workers':args.workers,
                'batch_elapsed_seconds':time.monotonic()-started}
    (args.output/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')


if __name__ == '__main__':
    if not __debug__: raise RuntimeError('Do not run exact checks with python -O')
    main()
