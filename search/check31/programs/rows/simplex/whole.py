"""All equations of the complete model evaluated with my coordinate values on formal examples.

Only equations whose coordinates all have a value in truth.py are counted. This tests that a name means the same thing
in the other modules (in particular spectral words, inc_A, swap, rect_mix, spectral roots).
"""
import sys, time, numpy as np
from collections import defaultdict, Counter
import capture, truth, model_log
case,fn,num=sys.argv[1],sys.argv[2],int(sys.argv[3]); t0=time.time()
s=capture.build(case); names={i:k for k,i in s.ids.items()}
rng=np.random.default_rng(17); log=[(f,l,x) for k,f,l,fn_,x in model_log.LOG if k=='E']
done=0; bad=Counter(); ok=Counter(); unk=Counter(); un=Counter(); touch=Counter()
def fam(n):
    if isinstance(n[0],tuple): return 'pair' if isinstance(n[1],tuple) else n[1]
    return ':'.join(n[:2]) if n[0] in ('spectral','joint') and isinstance(n[1],str) else n[0]
for E in truth.load(fn):
    ex=truth.formal(E,rng)
    if ex is None: continue
    x={}
    for i,n in names.items():
        try: x[i]=ex.val(n)
        except (KeyError,IndexError): unk[fam(n)]+=1
    for f,l,row in log:
        if any(i not in x for i in row): un[f]+=1; continue
        v=sum(c*x[i] for i,c in row.items()); m=sum(abs(c*x[i]) for i,c in row.items())
        ok[f]+=1
        if m>1e-12:
            for q in {fam(names[i]) for i in row}: touch[q]+=1
        if abs(v)>1e-9*(1+m):
            bad[f,l]+=1
            if bad[f,l]<3: print('NONZERO',f,l,v,m,[names[i] for i in row][:3])
    done+=1
    if done==num: break
print(case,'graphs',done,'equations evaluated',sum(ok.values()),'nonzero',sum(bad.values()),'not evaluated',dict(un),'names without value',dict(unk),round(time.time()-t0,1))
print('   equations with nonzero terms touching a family',dict(touch))
