"""Test of the bound table apriori.bound with POSITIVE Gram matrices: three orthonormal sets of ten vectors in C^D or R^D, each span contains psi, 0 < p_i <= 1/9 with equality for some i.
The graph is an arbitrary triangle-free graph from the generator that has nothing to do with the vectors, so the zeros of the graph do not hold; the bounds that come from
|<u,v>| <= |u||v| must hold nevertheless.  evalmodel.py is executed with its assertions about zeros removed (they do not hold here); nothing else is changed.
Bounds that use the zeros are skipped: root entries of complete neighbourhoods, moment of adjacent pairs with both marks (exact value), and the variables of vanishes()."""
import sys,collections,time,re; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); from bench import *
import mytypes as T, apriori as A
src=open(ELEM+'/control/evalmodel.py').read(); n0=src.count('assert '); src=re.sub(r"else: assert [^\n]*",'else: pass',src); src=re.sub(r"; assert abs\(G\[a,a\]-G\[a,0\]\)<TOL",'',src); src=re.sub(r"(?m)^(\s*)if k in vals: assert .*$",r'\1if k in vals and abs(vals[k])>abs(v): return',src); src=re.sub(r"(?m)^(\s*)if \(a-b\)%2==0 and d<=e: assert .*$",r'\1pass',src); src=re.sub(r"(?m)^(\s*)else: pass; ?$",r'\1else: pass',src)
print('assertions before',n0,'after',src.count('assert '),flush=True); ev=type(sys)('ev'); exec(compile(src,'evalmodel_without_zero_asserts','exec'),ev.__dict__)
t=time.time(); M=Model(); ev.WORDS.clear(); ev.setup(M.ids); names=[q[0] for q in M.ids if isinstance(q[0],tuple) and q[1:]==('r',)]; cl=A.Classes([k for n in names for k in T.images(n)]); C3=[list(range(10*c,10*c+10)) for c in range(3)]
def kind(q):
    if isinstance(q[0],tuple): return 'pair:'+(q[1] if isinstance(q[1],str) else 'p' if len(q)==2 else 'diag' if q[1]==q[2] else 'root' if q[2] in(1,2) else 'cell')
    return ':'.join([str(q[0])]+([str(q[1])] if isinstance(q[1],str) else []))
def uses_zeros(q):
    if A.vanishes(q) or q[1:]==((0,1),((0,1),),(0,1)): return True
    if isinstance(q[0],tuple) and len(q)==3 and q[2] in (1,2) and not isinstance(q[1],str): return A.whole(q[0],A.cells(q[0][2])[q[1]-3],q[2]-1)
    return False
def vectors(D,rng,real):
    G=[]
    for c in range(3):
        while True:
            p=1+.35*rng.normal(size=10); p[:rng.integers(1,6)]=9; p=np.abs(p); p[p==9]=10/9; k=p==10/9; p[~k]*=(10-p[k].sum())/p[~k].sum()
            if p.min()>0 and p.max()<=10/9+1e-15: p/=10; break
        X=rng.normal(size=(D,10))+(0 if real else 1j)*rng.normal(size=(D,10)); X[:,0]=0; X[0,0]=1; U,_=np.linalg.qr(X); U[:,0]=0; U[0,0]=1; W=rng.normal(size=(10,10))+(0 if real else 1j)*rng.normal(size=(10,10)); W[:,0]=np.sqrt(p); Q,R=np.linalg.qr(W); Q[:,0]*=np.sign(Q[0,0].real/1.); Q=Q/np.exp(1j*np.angle(Q[0,0])) if not real else Q*np.sign(Q[0,0]); V=U@Q.conj().T; assert abs(V.conj().T@V-np.eye(10)).max()<1e-10; f=V*(V.conj().T[:,0])[None,:]; assert abs(f.sum(1)-np.eye(D)[0]).max()<1e-10; G.append(f)
    f=np.concatenate(G,1); return f.conj().T@f
worst=collections.defaultdict(float); live=collections.Counter(); over=[]; seen=collections.defaultdict(set); njobs=0
for h,(seed,D,real) in enumerate([(1,10,True),(2,10,False),(21,10,True),(26,10,False),(3,12,True),(23,11,False),(4,16,True),(27,14,False),(5,28,False),(28,10,True)]):
    try: a=adjacency(seed,True if seed>20 else None)
    except ValueError: print('no graph',seed); continue
    F_=vectors(D,np.random.default_rng(seed),real); assert np.linalg.eigvalsh(F_).min()>-1e-12; cfg=ev.Config(C3,a,F_); assert cfg.p.max()<=1/9+1e-12; vals,freq,miss=ev.evaluate(cfg,{q:i for q,i in M.ids.items() if q[0]!='moment' or len(q[1])<4},M.reps); njobs+=1
    for q,j in M.ids.items():
        if j not in vals or uses_zeros(q): continue
        c=cl(q); lo,hi=A.bound(q); v=float(np.real(vals[j]))
        if c is None: P=1.
        elif isinstance(c[1],tuple): P=min(1.,sum(freq.get(k,0) for k in cl.root[c[1][3]]))
        else: P=sum(freq.get(k,0) for k in c[1])
        if P==0: assert abs(v)<1e-9,(q,v); continue
        seen[kind(q)].add(j); top,bot=float(hi)*P,float(lo)*P; r=max(v/top if top>0 else (0 if v<1e-9 else 99),v/bot if bot<0 else (0 if v>-1e-9 else 99)); worst[kind(q)]=max(worst[kind(q)],r)
        if r>1+1e-7: over.append((r,q,v,P,seed,D))
    print('graph',seed,'dimension',D,'real' if real else 'complex','lowest eigenvalue %.1e'%np.linalg.eigvalsh(F_).min(),'bounds violated so far',len(over),'%.0fs'%(time.time()-t),flush=True)
print('configurations',njobs,'violations',len(over),sorted(over,key=lambda x:-x[0])[:6])
for k in sorted(worst): print('  %-20s variables %6d  largest value/bound %.3f'%(k,len(seen[k]),worst[k]))
