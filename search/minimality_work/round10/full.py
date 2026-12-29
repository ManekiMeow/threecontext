"""Full-size run of a refined model (all 2041 pair types) with Astra's own solve settings; stores the iterate. Exact rounding is done separately (certify.py).
usage: full.py TAG THREADS SAME OTHER TWICE JOINT [key=value ...]   keys: neg=a,b  q=a,b  elo=, ehi=, irr= (at most that many irregular pairs)  reg=1e-8  its=150  all=1 (all dimensions)"""
import sys,types,time,json; from fractions import Fraction as F
import refine; from refine import install,S; import whole,generate,run_whole; from model import total,System; from generate import scale; from generate_projections import select_equations; import numpy as np
tag,threads,same,other,tw,joint=sys.argv[1],int(sys.argv[2]),sys.argv[3],sys.argv[4],sys.argv[5],bool(int(sys.argv[6])); o=dict(a.split('=') for a in sys.argv[7:])
def model():
    install(same,other,tw); kw=dict(dimension19='all' not in o,spectra=True,joint=joint)
    if 'neg' in o: kw['negative_window']=tuple(F(x) for x in o['neg'].split(','))
    if 'q' in o: kw['q_window']=tuple(F(x) for x in o['q'].split(','))
    s=whole.problem(**kw); E=300*total(p.r for p in s.rows(1) if p.edges)
    if 'elo' in o: s.pos.append(E-int(o['elo'])*s.one)
    if 'ehi' in o: s.pos.append(int(o['ehi'])*s.one-E)
    if 'irr' in o: bad=lambda p:(lambda b,c:(b==c==0) or b>1 or c>1)(p.counts[1][2],p.counts[2][2]); s.pos.append(int(o['irr'])*s.one-135*total(p.r for p in s.rows(0) if bad(p)))
    return s
if __name__=='__main__':
    t=time.time(); s=model(); print(tag,sys.argv[2:],'variables',len(s.ids),'blocks',len(s.blocks),'equations',len(s.eq),'inequalities',len(s.pos),'%.0fs'%(time.time()-t),flush=True)
    json.dump(sys.argv[1:],open(S+f'split/{tag}.args.json','w')); old=generate.solve
    def solve(system,objective=None,refine=False,*,options=None): return old(system,objective,refine,options={**(options or {}),'max_threads':threads})
    generate.solve=solve; run_whole.check=lambda *a:(_ for _ in ()).throw(ValueError('no strict separation'))
    run_whole.explore(s,types.SimpleNamespace(normalize=True,penalty=5,regularization=float(o.get('reg','1e-8')),iterations=int(o.get('its','150')),iterate=S+f'split/{tag}.npz',certificate=None,involution=False)); print('done %.0fs'%(time.time()-t),flush=True)
