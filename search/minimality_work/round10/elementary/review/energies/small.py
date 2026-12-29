"""The code itself on a few degree classes (elem.problem, 14 of the 44 classes), compared row by row with the statements: the stored rows and the code agree with the same formulas.
usage: small.py   (about a minute, 0.6 GB)"""
import sys,time; t=time.time(); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); import bench; from bench import *
D=sorted({(1,7),(7,1),(2,3),(3,2),(2,2),(3,3),(2,4),(4,2),(3,4),(4,3),(1,8),(8,1),(2,7),(7,2)}); s=elem.problem(D,False,'leaf'); print('built %.0fs'%(time.time()-t),len(s.ids),'variables',len(s.eq),len(s.pos),len(s.blocks),flush=True)
class Small:
    def __init__(m):
        m.ids=dict(s.ids); m.reps={q[0] for q in m.ids if isinstance(q,tuple) and q and isinstance(q[0],tuple)}; m.g={}
        for k,Tb in (('E',s.eq),('I',s.pos),('G',s.blocks)):
            for i,(f,g) in enumerate(zip(Tb,Tb.tags)): m.g.setdefault((k,elem.line(g)),[]).append(Row(k,i,elem.line(g),f,{}))
        m.count={k:len(v) for k,v in m.g.items()}
    def rows(m,k,l): return m.g.get((k,l),[])
    def lines(m): return m.count
bench.Model=Small; import expected as EX
ok=True
for key in EX.MINE:
    rows=EX.M.rows(*key); exp=EX.expand(EX.EXP[key]); inv=defaultdict(list) if 'defaultdict' in globals() else {}
    from collections import defaultdict as dd
    inv=dd(list)
    for k,v in exp.items():
        for c in v: inv[c].append(k)
    used=set(); wrong=0
    for r in rows:
        free=[k for k in inv.get(EX.canon(r.form),[]) if k not in used]
        if free: used.add(free[0])
        else: wrong+=1
    good=not wrong and len(used)==len(exp)==len(rows); ok&=good; print(key,len(rows),'expected',len(exp),'wrong',wrong,'OK' if good else 'DIFFERENT')
import resource; print('ALL AS STATED' if ok else 'DIFFERENCES','%.0fs'%(time.time()-t),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB')
