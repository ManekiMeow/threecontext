"""Astra's averaged model with the partner columns of the one-root Gram blocks split by the degree class of the partner. A refinement only adds valid conditions: partners of a root lie in one context, so their events are orthogonal and any partition of them gives orthogonal column vectors.
usage: refine.py OUT.pkl SAME OTHER TWICE JOINT [WINDOW lo hi]   SAME, OTHER, TWICE: none, flags, side, full; JOINT 0/1"""
import sys,pickle,time; sys.setrecursionlimit(10000)
from fractions import Fraction as F
import os; S=os.environ.get('H33_WORK','.')+'/'; R=os.path.join(os.path.dirname(os.path.abspath(__file__)),'model'); sys.path.insert(0,R)
import whole,twice,inspect
from model import Form,total
from projections import Projected
G={'none':None,'flags':lambda d:(d[0]<=2,d[1]<=2),'side':lambda d:(min(max(d[0],2),4),min(max(d[1],2),4)),'full':lambda d:d}
def install(same='none',other='none',tw='none'):
    def grouped(self,d):
        Projected.grouped(self,d)
        for dest in [0,1]:
            g=self.blocks[dest-2]; cols={}; h=G[(same,other)[dest]]
            for i,p in enumerate(self.rows(dest,d)):
                name=(p.edges,tuple(a[2] for a in p.counts))+((h(p.degree(1)),) if h else ())
                cols.setdefault(name,[]).append(i+6)
            ids=[[i] for i in range(1,6)]+list(cols.values())
            self.blocks[dest-2]=[[total(g[i][j] for i in l for j in r) for l in ids] for r in ids]
    whole.Whole.grouped=grouped
    if G[tw]:
        src=inspect.getsource(twice); old='        data = output[name]\n'; assert src.count(old)==1
        ns=twice.__dict__; ns['PART']=G[tw]; exec(compile(src.replace(old,'        name += (PART(p.degree(1)),)\n'+old),'twice_split','exec'),ns)
def dump(s,path):
    d=dict(ids=s.ids,eq=[dict(r) for r in s.eq],pos=[dict(r) for r in s.pos],blocks=[[[dict(x) for x in row] for row in b] for b in s.blocks],pairs={k:(dict(p.r),p.degree(0) if p.r else None,p.degree(1) if p.r else None) for k,p in s.pairs.items()})
    pickle.dump(d,open(path,'wb'),protocol=4)
if __name__=='__main__':
    t=time.time(); a=sys.argv; out,same,other,tw,joint=a[1],a[2],a[3],a[4],bool(int(a[5])); install(same,other,tw)
    kw=dict(dimension19=True,spectra=True,joint=joint)
    if len(a)>6: kw['negative_window']=(F(a[6]),F(a[7]))
    s=whole.problem(**kw); sizes=sorted((len(b) for b in s.blocks),reverse=True); print(out,'variables',len(s.ids),'blocks',len(s.blocks),'equations',len(s.eq),'inequalities',len(s.pos),'largest blocks',sizes[:12],'%.0fs'%(time.time()-t),flush=True); dump(s,out)
