"""All equations of the four parts on configurations with 42 of the 44 ordered degree classes: value and size of the terms.  An equation with nonzero terms and value 0 is confirmed as an identity."""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *; from own import configs
import time
M=Model(); F=('elem.py','marginals.py','fan.py','edge_commutator.py','rootwords.py','incidence.py','incidence_projection.py','swapped.py','swapped_twice.py','pathcov.py','wedges.py'); R=[r for k,l in M.lines() if k=='E' and l.split(':')[0] in F for r in M.rows(k,l)]
worst=Counter(); seen=Counter(); tested=set(); num=0; t=time.time()
for a in ([sys.argv[1:]] if sys.argv[1:] else (['walk','graphs_walk_2.pkl'],['walk','graphs_walk_4.pkl'],['leaf','1','2'],['stored','20','26'])):
    for name,c in configs(a):
        x=M.x(c); num+=1
        for r in R:
            v,s=M.value(r,x),M.scale(r,x); worst[r.line]=max(worst[r.line],abs(v)/(1e-6+s))
            if s>1e-6: tested.add((r.line,r.index))
        if time.time()-t>90: break
for l in sorted(worst): print('%-42s rows %3d  with nonzero terms %3d  |value|/size of terms <= %.0e'%(l,M.lines()['E',l],sum(q[0]==l for q in tested),worst[l]))
pickle.dump((tested,dict(worst),num),open('eq_%s.pkl'%'_'.join(sys.argv[1:]),'wb'))
print('configurations',num,'%.0fs'%(time.time()-t))
