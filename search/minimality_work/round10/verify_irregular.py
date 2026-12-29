"""Exact integer check of irregular.json.gz: the averaged model of search/degree30 (branch research/ghz-pair-reflection, commit 7f81bfb) for dimension 19 has no solution with at least K irregular same-context pairs (no common neighbour, or two or more on one side). Only integers; the leftover is priced by verify_rank_two.error_cost.
usage: DEGREE30=.../search/degree30 python3 verify_irregular.py [K ...]    default 30 41"""
import sys,os,json,gzip; sys.path.insert(0,os.environ['DEGREE30']); sys.setrecursionlimit(10000)
from whole import problem; from model import total; from verify_rank_two import verify
s=problem(dimension19=True,spectra=True); bad=lambda p:(lambda b,c:(b==c==0) or b>1 or c>1)(p.counts[1][2],p.counts[2][2]); irr=135*total(p.r for p in s.rows(0) if bad(p)); s.pos.append(None)
cert=json.loads(gzip.decompress(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'irregular.json.gz'),'rb').read()))
for K in map(int,sys.argv[1:] or (30,41)): s.pos[-1]=irr-K*s.one; print('at least',K,'irregular pairs:'); verify(s,cert)
