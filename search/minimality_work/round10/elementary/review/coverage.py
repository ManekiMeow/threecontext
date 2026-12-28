"""all equations of the model on many formal configurations; coverage of pair types, rows and variables.  usage: coverage.py stored|random SECONDS SEED"""
import time; t0=time.time()
from bench import *; from scipy import sparse
mode,T,seed=sys.argv[1],float(sys.argv[2]),int(sys.argv[3]); M=Model(); n=max(M.ids.values())+1; tags=[]; I,J,V=[],[],[]
for (k,l) in sorted(M.lines()):
    if k!='E': continue
    for r in M.rows(k,l):
        for i,c in r.form.items(): I.append(len(tags)); J.append(i); V.append(c)
        tags.append(l)
E=sparse.csr_matrix((np.array(V,float),(I,J)),shape=(len(tags),n)); A=abs(E); allow={int(a) for a in open(SCR+'/elem/keep_two_mid_three.txt').read().split()}; name={M.ids[q,'r'] if (q,'r') in M.ids else None:q for q in M.reps}
seen=set(); rows=np.zeros(len(tags),bool); assigned=np.zeros(n,bool); bad=Counter(); k=0; mom=np.array([l.startswith('model.py') for l in tags]); done=0; rng=random.Random(seed); order=[('graphs.txt',i) for i in range(434)]+[('graphs2.txt',i) for i in range(163)]; rng.shuffle(order); used=[]
while time.time()-t0<T:
    try:
        if mode=='stored': f,i=order[k]; c=config(i,file=f); what='%s:%d'%(f,i)
        else: c=config(seed+k,leaf=[None,True][k%2]); what='seed %d'%(seed+k)
    except (ValueError,AssertionError): k+=1; continue
    except IndexError: break
    k+=1; ids=M.ids if done%12==0 else {q:i for q,i in M.ids.items() if q[0:1]!=('moment',)}; vals,freq,miss=evalmodel.evaluate(c,ids,M.reps); x=np.zeros(n); x[list(vals)]=list(vals.values()); x[0]=1; assert not miss,(what,miss[:2]); assigned[list(vals)]=True; s=A@x.clip(-1e9,1e9)*0+A@abs(x); e=E@x; full=done%12==0; done+=1
    b=(abs(e)>1e-8*(1+s))&(full|~mom)
    for i in np.flatnonzero(b): bad[tags[i]]+=1
    rows|=(s>1e-10)&(full|~mom); new={M.ids[q,'r'] for q in types(c.adj) if (q,'r') in M.ids}
    if new-seen: used.append(what)
    seen|=new
print(mode,seed,'configurations',done,'pair types',len(seen),'of these allowed',len(seen&allow),'of',len(allow),'equations met',int(rows.sum()),'of',len(tags),'violations',dict(bad),'%.0fs'%(time.time()-t0)); pickle.dump((seen,rows,assigned,used),open('cov_%s_%d.pkl'%(mode,seed),'wb'))
