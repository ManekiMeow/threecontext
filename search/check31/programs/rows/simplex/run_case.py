"""Compare every row of the simplex area in the full model of one case with direct values on formal examples.

usage: run_case.py CASE graphfile first last [seed]
"""
import sys, time, numpy as np
from collections import defaultdict
from math import lcm
import capture, truth, direct
from truth import clip

case,fn,lo,hi=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]); seed=int(sys.argv[5]) if len(sys.argv)>5 else 1
t0=time.time()
s=capture.build(case); src=capture.rows_by_source()
names={i:k for k,i in s.ids.items()}
print(case,'model',len(s.ids),'rows of the area',{k:len(v) for k,v in src.items()} if '-v' in sys.argv else sum(map(len,src.values())),round(time.time()-t0,1),flush=True)
blocks=capture.OUT['joint_simplex'][-1][0]; two=capture.OUT['joint_simplex_two'][-1][0]; en=capture.OUT['joint_simplex_energy'][-1][0]
res=capture.OUT['joint_residual'][-1][0]; sc=capture.OUT['joint_scatter'][-1][0]
assert all(len(capture.OUT[m])==1 for m in capture.OUT)
assert capture.OUT['joint_scatter'][0][2]=={'flow':True,'z':True,'compact':False}
views=list(s.views)
ids_of=lambda L:{id(b) for b in L}

# ------- labelled list of tests: (source, label, form, direct function)
tests=[]
def G(source,key,labels,M,kind):
    o,d=key
    for i in range(len(labels)):
        for j in range(len(labels)):
            tests.append((source,(o,d,kind,labels[i],labels[j]),M[i][j],('G',o,d,kind,tuple(labels),i,j)))
where={'base':('joint_simplex.py',156),'simplex':('joint_simplex.py',158),'paths':('joint_simplex.py',180),'spread':('joint_simplex.py',182)}
seen=defaultdict(set)
for (o,d,kind),(labels,M) in blocks.items():
    q=where[kind]; seen[(*q,'G')].add(id(M)); G(q,(o,d),list(labels),M,kind)
for (o,d,kind),(labels,M) in two.items():
    q=('joint_simplex_two.py',62 if kind=='extended' else 78); seen[(*q,'G')].add(id(M)); G(q,(o,d),list(labels),M,kind)
for (o,d,kind),(labels,M) in en.items():
    q=('joint_simplex_energy.py',163 if kind=='labels' else 224 if kind=='edges' else 120); seen[(*q,'G')].add(id(M)); G(q,(o,d),list(labels),M,kind)
for (o,d,tag),M in res.items():
    seen['joint_residual.py',157,'G'].add(id(M))
    for i in range(len(M)):
        for j in range(len(M)): tests.append((('joint_residual.py',157),(o,d,tag,i,j),M[i][j],('R',o,d,tag,0,i,j)))
for k,v in seen.items(): assert v=={id(b) for b in src[k]},k
assert {k for k in src if k[2]=='G'}==set(seen)
# scalar forms, in the order in which the functions append them
def P(file,line,labels,mk):
    L=src[file,line,'P']; assert len(L)==len(labels),(file,line,len(L),len(labels))
    for f,l in zip(L,labels): tests.append(((file,line),l,f,mk(l)))
keys=list(res)
P('joint_residual.py',141,[k for k in keys if not k[2]],lambda l:('R',*l,1))
P('joint_residual.py',142,keys,lambda l:('R',*l,2))
P('joint_residual.py',146,keys,lambda l:('R',*l,3))
cells=[(o,dest,key,hit,c) for (o,dest),T in sc.items() for key,row in T.items() for hit,c in row.items()]
P('joint_scatter.py',57,[c[:4] for c in cells if c[4].n>=2],lambda l:('S',*l,0))
P('joint_scatter.py',60,[(*c[:4],i) for c in cells for i in (1,2,3)],lambda l:('S',*l))
lab=[]
for (o,dest),T in sc.items():
    for key in T:
        if not dest:
            e,h,d=key; flip=((o[0],o[2],o[1]),(e[::-1],h[::-1],d[::-1]))
            if (o,key)>flip: continue
        lab.append((o,dest,key))
P('joint_scatter.py',224,lab,lambda l:('B',*l))
deg={o:sorted({p.degree() for p in v.rows(0)}) for o,v in s.views.items()}
P('joint_simplex_energy.py',138,[(o,d) for o in views for d in deg[o]],lambda l:('Z',*l))
P('joint_simplex_energy.py',189,[(o,i) for o in views for i in range(6)],lambda l:('X',l[0],lcm(*(h[0] for h in deg[l[0][1],l[0][0],l[0][2]])),l[1]))
for f in src.get(('joint_simplex.py',95,'P'),[]):
    (i,c),=f.items(); assert c==1 and names[i][0]=='simplex' and names[i][5] in ('norm','energy') and len(names[i])==6
for (file,line,kind),L in src.items():
    if kind=='E':
        for i,f in enumerate(L): tests.append(((file,line),(i,),f,('0',)))
# localized rows: K*frequency +- coordinate
K={'inc_A':1,'simplex':10,'simplex_energy':10,'rect_mix':4}
L=src['joint_five.py',181,'P']; pos=0
for name,i in s.ids.items():
    if name[:2]==('spectral','word'): cap,o,d=1,*name[2:4]
    elif name[0] in K: cap,o,d=K[name[0]],*name[1:3]
    else: continue
    for sign in (1,-1): tests.append((('joint_five.py',181),(name,sign),L[pos],('L',cap,o,d,name,sign))); pos+=1
assert pos==len(L)
done={(*t[0],k) for t in tests for k in 'EPG' if (*t[0],k) in src}
left=set(src)-done-{('joint_simplex.py',95,'P'),('joint_corr_any.py',91,'P')}
print('sources without test:',left,flush=True)

used=sorted({i for _,_,f,_ in tests for i,c in f.items() if c}); pos={i:k for k,i in enumerate(used)}
rows,cols,co=[],[],[]
for r,(_,_,f,_) in enumerate(tests):
    for i,c in f.items():
        if c: rows.append(r); cols.append(pos[i]); co.append(float(c))
rows,cols,co=map(np.array,(rows,cols,co))
print(len(tests),'forms',len(used),'coordinates',round(time.time()-t0,1),flush=True)

graphs=truth.load(fn); rng=np.random.default_rng(seed); total=defaultdict(int); live=defaultdict(int); bad=0; everlive=np.zeros(len(tests),bool); cov=set(); ngraph=0
for g in range(lo,min(hi,len(graphs))):
    t1=time.time(); ex=truth.formal(graphs[g],rng)
    if ex is None: print('graph',g,'has no data'); continue
    assert ex.maximal()
    x=np.array([ex.val(names[i]) for i in used])
    val=np.bincount(rows,co*x[cols],minlength=len(tests)); mag=np.bincount(rows,abs(co*x[cols]),minlength=len(tests))
    cache={}
    def want(q):
        k=q[0]
        if k=='0': return 0.
        if k=='G':
            z=q[1:5]
            if z not in cache: cache[z]=direct.block(ex,q[1],q[2],q[4],q[3])
            return cache[z][q[5],q[6]]
        if k=='R':
            z=q[:4]
            if z not in cache: cache[z]=direct.residual(ex,*q[1:4],q[1][1])
            return cache[z][0][q[5],q[6]] if q[4]==0 else cache[z][q[4]]
        if k=='S':
            z=q[:5]
            if z not in cache: cache[z]=direct.scatter(ex,*q[1:5])
            return cache[z][q[5]]
        if k=='B': return direct.budget(ex,*q[1:])
        if k=='Z': return direct.zrest(ex,*q[1:])
        if k=='X':
            z=q[:3]
            if z not in cache: cache[z]=direct.exchange(ex,q[1],q[2])
            return cache[z][q[3]]
        if k=='L': return q[1]*ex.rootdata(q[2],q[3]).get('r',0)+q[5]*ex.val(q[4])
    w=np.array([want(t[3]) for t in tests])
    err=abs(val-w); tol=1e-9*(1+mag+abs(w)); B=np.nonzero(err>tol)[0]
    for r,(q,_,f,_) in enumerate(tests):
        total[q]+=1; live[q]+=mag[r]>1e-12
    everlive|=mag>1e-12; cov|=set(ex.pairs); ngraph+=1
    for r in B[:20]: print('MISMATCH graph',g,tests[r][0],tests[r][1],val[r],w[r])
    bad+=len(B)
    print('graph',g,'profiles',len(ex.pairs),'compared',len(tests),'nonzero',int((mag>1e-12).sum()),'mismatches',len(B),'max error',err.max(),round(time.time()-t1,1),flush=True)
print(case,'total mismatches',bad)
cat={(o,p.colours[1],bool(p.edges),p.counts) for o,v in s.views.items() for p in v.pairs.values()}
print(case,'graphs',ngraph,'pair profiles seen',len(cov&cat),'of',len(cat),'outside the catalogue',len(cov-cat),'coordinates',len(used))
num=defaultdict(int); alive=defaultdict(int)
for r,t in enumerate(tests): num[t[0]]+=1; alive[t[0]]+=bool(everlive[r])
for q in sorted(total): print('  ',q,'forms',num[q],'nonzero at least once',alive[q],'comparisons',total[q],'with nonzero terms',live[q])
