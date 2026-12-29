"""Full dimension-19 model plus: at least N0 of the 135 same-context pairs are irregular (none, or two or more common neighbours on a side)."""
import sys,types,time; from pathlib import Path
import os; R=os.environ['DEGREE30']; sys.path.insert(0,R); sys.setrecursionlimit(10000)
from fractions import Fraction as F; from whole import problem; from model import total; import run_whole, generate
N0,tag,threads=int(sys.argv[1]),sys.argv[2],int(sys.argv[3]); kw=dict(dimension19=True,spectra=True)
if len(sys.argv)>4: a,b=sys.argv[4].split(','); kw=dict(dimension19=True,negative_window=(F(a),F(b)))
s=problem(**kw); bad=lambda p:(lambda b,c:(b==c==0) or b>1 or c>1)(p.counts[1][2],p.counts[2][2])
s.pos.append(135*total(p.r for p in s.rows(0) if bad(p))-N0*s.one); print('N0',N0,'variables',len(s.ids),'blocks',len(s.blocks),flush=True)
old=generate.solve
def solve(system,objective=None,refine=False,*,options=None): return old(system,objective,refine,options={**(options or {}),'max_threads':threads})
generate.solve=solve; S=os.environ.get('H33_WORK','.')+'/runs/'
run_whole.explore(s,types.SimpleNamespace(normalize=True,penalty=5,regularization=1e-8,iterations=150,iterate=S+f'irr_{tag}.npz',certificate=Path(S+f'irr_{tag}.json.gz'),involution=False)); print('done',Path(S+f'irr_{tag}.json.gz').exists())
