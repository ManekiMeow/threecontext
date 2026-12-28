"""choose graphs that cover the allowed pair types and evaluate all equations (with moments).  usage: cover_eval.py OUT part parts SECONDS file ..."""
import sys,time; t0=time.time(); sys.path.insert(0,'..'); from bench import *; from scipy import sparse
out,part,parts,T,*files=sys.argv[1:]; part,parts,T=int(part),int(parts),float(T); M=Model(); n=max(M.ids.values())+1; allow={int(a) for a in open(SCR+'/elem/keep_two_mid_three.txt').read().split()}
MK=[1023<<10*c for c in range(3)]; NUM={}
sw=lambda z:(z[1],z[0],z[2])
for q in M.reps:
    if (q,'r') in M.ids:
        c,e,nn=q; v=[q,(c,e,tuple(map(sw,nn)))] if c==(0,0) else [q,(c,e,(sw(nn[1]),sw(nn[0]),sw(nn[2])))]
        if c==(0,0): v+=[(c,e,(z[0],z[2],z[1])) for c,e,z in v]
        for w in v: assert NUM.get(w,M.ids[q,'r'])==M.ids[q,'r']; NUM[w]=M.ids[q,'r']
def fast(N):
    s=set()
    for i in range(30):
        for j in range(30):
            if i==j: continue
            A,B=i//10,j//10; x=N[i]&~(1<<j); y=N[j]&~(1<<i); t=[((x&~y&m).bit_count(),(y&~x&m).bit_count(),(x&y&m).bit_count()) for m in MK]; e=((0,1),) if N[i]>>j&1 else ()
            for o in ([(A,z,3-A-z) for z in range(3) if z!=A] if A==B else [(A,B,3-A-B)]): s.add(NUM[(0,0) if A==B else (0,1),e,(t[o[0]],t[o[1]],t[o[2]])])      # KeyError: a type that the model does not have
    return s
G={}
for f in files:
    for l in open(f):
        w=l.split()
        if len(w)==31: G[' '.join(w[1:])]=1
A={}
for g in G:
    A[g]=fast([int(v,16) for v in g.split()])
need=set().union(*A.values())&allow; total_=len(need); chosen=[]
while need: g=max(A,key=lambda g:(len(A[g]&need),g)); chosen.append(g); need-=A[g]
print('graphs',len(A),'cover',total_,'allowed types; chosen',len(chosen),'%.0fs'%(time.time()-t0),flush=True); open(out+'_chosen.txt','w').write('\n'.join(chosen))
if parts:
    I,J,V,tags=[],[],[],[]
    for (k,l) in sorted(M.lines()):
        if k!='E': continue
        for r in M.rows(k,l):
            for i,c in r.form.items(): I.append(len(tags)); J.append(i); V.append(c)
            tags.append((l,r.index))
    E=sparse.csr_matrix((np.array(V,float),(I,J)),shape=(len(tags),n)); B=abs(E); met=np.zeros(len(tags),bool); asg=np.zeros(n,bool); bad=Counter(); done=0; worst=0
    for k,g in enumerate(chosen):
        if k%parts!=part: continue
        if time.time()-t0>T: break
        N=[int(v,16) for v in g.split()]; a=np.array([[bool(N[i]>>j&1) for j in range(30)] for i in range(30)]); c=config(1000+k,a=a); vals,freq,miss=evalmodel.evaluate(c,M.ids,M.reps); assert not miss; x=np.zeros(n); x[list(vals)]=list(vals.values()); x[0]=1; asg[list(vals)]=True; e=abs(E@x); s=B@abs(x); q=e/(1e-12+s); worst=max(worst,(q*(s>1e-10)).max())
        for i in np.flatnonzero(e>1e-8*(1+s)): bad[tags[i][0]]+=1
        met|=s>1e-10; done+=1
        if done%20==0: print(done,'graphs, equations met',int(met.sum()),'of',len(tags),'violations',dict(bad),'largest relative error %.1e'%worst,'%.0fs'%(time.time()-t0),flush=True)
    print('END',done,'graphs, equations met',int(met.sum()),'of',len(tags),'violations',dict(bad),'%.0fs'%(time.time()-t0)); pickle.dump(([t for t in tags],met,asg,done),open(f'{out}_{part}.pkl','wb'))
