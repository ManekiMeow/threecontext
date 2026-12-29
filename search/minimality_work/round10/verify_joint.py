"""Exact integer check of joint_all.json.gz (every dimension) or joint19.json.gz (dimension 19): the averaged model of search/degree30 (branch research/ghz-pair-reflection, commit 7f81bfb) with --joint has no solution once the partner columns of the one-event Gram blocks are kept apart by the degrees of the partner (refine.install).
Only integers. The leftover of the multipliers is priced by verify_rank_two.error_cost of that branch. The conclusion is exactly as good as the conditions of that model.
usage: DEGREE30=.../search/degree30 python3 verify_joint.py [all|19]      (about one minute, 0.6 GB)"""
import sys,os,json,gzip; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import refine; import whole; from verify_rank_two import verify
which=sys.argv[1] if len(sys.argv)>1 else 'all'; assert which in('all','19')
refine.install('full','full','full'); s=whole.problem(dimension19=which=='19',spectra=True,joint=True); print('model','in dimension 19' if which=='19' else 'in every dimension'); verify(s,json.loads(gzip.decompress(open(os.path.join(H,f'joint{"19" if which=="19" else "_all"}.json.gz'),'rb').read())))
