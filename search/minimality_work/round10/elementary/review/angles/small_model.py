"""Run the code under review on a few degree classes only and compare the rows of part "angles" that the code appends NOW with the rows rebuilt by symbolic.py.
(The stored complete model is one run of the same code; this shows that the rebuilt conditions follow the code and not only the stored file.)  usage: small_model.py CLASSES   e.g. 23 = degrees 2..3, 14 = degrees 1..4"""
import sys,time; t0=time.time(); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review/angles')
import bench; from bench import *
lo_,hi_=int(sys.argv[1][0]),int(sys.argv[1][1]); D=sorted((a,b) for a in range(lo_,hi_+1) for b in range(lo_,hi_+1) if a+b<=10 and max(a,b)>1)
m=elem.problem(D,False,''); print('classes',len(D),'built %.0fs'%(time.time()-t0),len(m.ids),'variables',flush=True)
class Small:
    ids=dict(m.ids); reps={q[0] for q in m.ids if isinstance(q,tuple) and q and isinstance(q[0],tuple)}; inv={v:k for k,v in ids.items()}; g={}
    for k,T_ in (('E',m.eq),('I',m.pos),('G',m.blocks)):
        for i,(f,t) in enumerate(zip(T_,T_.tags)): g.setdefault((k,elem.line(t)),[]).append(Row(k,i,elem.line(t),[[{a:int(c) for a,c in x.items() if c} for x in r] for r in f] if k=='G' else {a:int(c) for a,c in f.items() if c},{}))
    def rows(s,k,l): return s.g.get((k,l),[])
    def names(s,form): return {s.inv.get(i,1 if i==0 else i):c for i,c in form.items() if c}
bench.Model=Small
import runpy; sys.argv=['symbolic.py']; runpy.run_path('/tmp/claude-0/s/787916103361/scratchpad/review/angles/symbolic.py',run_name='__main__'); print('%.0fs'%(time.time()-t0))
