"""Averaged dimension-19 model without information from graphs: edge window, optionally at least K irregular same-context pairs. usage: window.py KIND THR LO HI K THREADS"""
from gstat import *; import cg as _cg
kind,thr,lo,hi,k0,threads=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]),int(sys.argv[6]); t0=time.time(); M=Model(kind,thr); M.edges(lo,hi); I=defaultdict(float)
for n,r in M.row.items():
    if n[0]=='s' and (n[2]>1 or n[1]==n[2]==0):
        for i,c in r.items(): I[i]+=c
if k0>0: M.pos.append({**{i:c/k0 for i,c in I.items()},0:-1.})
M.independent(); src=open(os.path.join(HERE,'cg.py')).read(); ns=dict(_cg.__dict__); exec(src[src.index('def conic2'):src.index('def score')].replace('st.max_threads=1',f'st.max_threads={threads}'),ns)
r,x,ids=ns['conic2'](M.eq,M.pos,M.blocks,0,150,False); print(f'edges in [{lo:g},{hi:g}] irregular at least {k0:g} classes {len(M.use)} shift {float(r.x[-1]):.3e} {r.status} res {r.r_prim:.0e} {r.r_dual:.0e} edges {sum(c*x[i] for i,c in M.row[EDGE].items()):.3f} irregular {sum(c*x[i] for i,c in I.items()):.3f} {time.time()-t0:.0f}s',flush=True)
