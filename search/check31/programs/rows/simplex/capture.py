"""Build the model of one case with the author's code and keep the labelled outputs of the simplex area."""
import model_log
from model_log import LOG
import joint_simplex, joint_simplex_two, joint_simplex_energy, joint_residual, joint_scatter, joint_corr_any
from collections import defaultdict
FILES=('joint_simplex.py','joint_simplex_two.py','joint_simplex_energy.py','joint_residual.py','joint_scatter.py','joint_corr_any.py')
OUT={}
def hook(mod,name):
    f=getattr(mod,name)
    def g(s,*a,**k):
        r=f(s,*a,**k); OUT.setdefault(mod.__name__,[]).append((r,a,k)); return r
    setattr(mod,name,g)
for m in (joint_simplex,joint_simplex_two,joint_simplex_energy,joint_residual,joint_scatter,joint_corr_any): hook(m,'apply')
_table=joint_simplex_energy.table
def rows_by_source():
    d=defaultdict(list)
    for kind,file,line,fn,x in LOG:
        if file in FILES or (file=='joint_five.py' and fn=='localize'): d[file,line,kind].append(x)
    return d
def build(case):
    import joint_five
    s=joint_five.model(case); joint_five.localize(s)
    return s
