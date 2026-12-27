"""Exact integer check of joint19.json.gz: the averaged model of search/degree30 (branch research/ghz-pair-reflection, commit 7f81bfb) with --joint --dimension19 has no solution once the partner columns of the one-event Gram blocks are kept apart by the degrees of the partner (refine.install).
Only integers. The leftover of the multipliers is priced by verify_rank_two.error_cost of that branch. The conclusion is exactly as good as the conditions of that model.
usage: DEGREE30=.../search/degree30 python3 verify_joint.py      (about one minute, 0.6 GB)"""
import sys,os,json,gzip; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import refine; import whole; from verify_rank_two import verify
refine.install('full','full','full'); s=whole.problem(dimension19=True,spectra=True,joint=True); verify(s,json.loads(gzip.decompress(open(os.path.join(H,'joint19.json.gz'),'rb').read())))
