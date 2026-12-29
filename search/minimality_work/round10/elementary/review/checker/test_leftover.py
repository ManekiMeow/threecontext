"""Test of myverify.bound (Lemma 2): the bound of sum_j v_j x_j must not be smaller than the true value.  x: positive Gram matrices as in test_psd.py on graphs that satisfy all facts
(two stored graphs without leaf, two random graphs with a leaf).  v: random integers with the sign of x_j (worst case), on all variables, on one kind, or on the variables of one pair type.
Variables whose bound uses the zeros of the graph get v_j=0.  Also: sum of all frequencies with both events in one context, and in two contexts: value and bound are exactly 1."""
import random; exec(open('test_psd.py').read().split('worst=collections')[0]); import myverify as V
exec(open('test_types.py').read().split('t=time.time(); tot=')[0].replace('import mytypes as T',''))
def matrix(N): return np.array([[bool(N[i][j//10]>>(j%10)&1) for j in range(30)] for i in range(30)])
R=random.Random(5); L=[]; t0=time.time(); S=list(stored('graphs.txt')); L+=[('noleaf',S[7]),('noleaf',S[300])]; tried=0
while sum(c=='leaf' for c,_ in L)<2 and time.time()-t0<60:
    N=grow(R,True); tried+=1
    if facts(N): L.append(('leaf',N))
print('graphs',[c for c,_ in L],'random graphs tried',tried,'%.0fs'%(time.time()-t0),flush=True); ids=M.ids; f,where=T.frequencies(ids); size={j:len(T.images(k)) for j,k in f.items()}; skip={j for q,j in ids.items() if uses_zeros(q)}; bykind=collections.defaultdict(list)
for q,j in ids.items():
    if j and j not in skip: bykind[kind(q)].append(j)
for h,(case,N) in enumerate(L):
    cfg=ev.Config(C3,matrix(N),vectors(12+h,np.random.default_rng(h),h%2==0)); vals,freq,miss=ev.evaluate(cfg,{q:i for q,i in ids.items() if q[0]!='moment' or len(q[1])<4},M.reps); x={j:float(np.real(v)) for j,v in vals.items() if j not in skip and j}
    out=[]
    for dest in (0,1): v={j:size[j] for j,k in f.items() if k[0]==(0,dest)}; out.append((sum(c*x.get(j,0) for j,c in v.items()),float(V.bound(v,ids,case)[0])))
    print(case,'sums of the frequencies (value, bound)',[(round(a,12),b) for a,b in out],flush=True); worst=(0,''); n=0
    live=[j for j in x if abs(x[j])>1e-12]; tests=[('all variables',live)]+[(k,[j for j in J if j in x and abs(x[j])>1e-12]) for k,J in bykind.items()]
    cnt=collections.Counter(j for j in live if j in f); top=sorted((j for j in live if j in f),key=lambda j:-x[j]*size[j])[:6]; inv={j:q for q,j in ids.items()}; tests+=[('type %d'%j,[i for i in live if isinstance(inv[i][0],tuple) and inv[i][0]==f[j]]) for j in top]
    for name,J in tests:
        if not J: continue
        for rep in range(1 if name=='all variables' else 2):
            v={j:(1 if x[j]>0 else -1)*R.randint(1,10**6) for j in J}; val=sum(c*x[j] for j,c in v.items()); b=float(V.bound(v,ids,case)[0]); n+=1; assert val<=b*(1+1e-9),(name,val,b); worst=max(worst,(val/b,name))
    print('   tests',n,'value <= bound always; largest value/bound %.3f'%worst[0],worst[1],'%.0fs'%(time.time()-t0),flush=True)
