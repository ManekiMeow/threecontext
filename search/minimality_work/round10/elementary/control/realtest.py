"""Every condition of the elementary model on true three-context paradoxes: H33, blow-ups of it (one with complex amplitudes) and blow-ups of the
certified paradoxes in search/pair_examples. No paradox with contexts of ten events is known, so the size n of a context is a parameter here: the
modules are copied with "10" replaced by n wherever it counts the events of a context, and with the cap p <= 1/9 for every degree type. n = 10 gives
the model itself up to the caps. For contexts of at most n events all inequalities and Gram blocks stay valid; equations that count events do not.
All variables are computed from the vectors (evalmodel.py), nothing is optimized. Rows for exactly thirty events (Q, D, curvature:71) must fail or are
checked in formal.py.   usage: realtest.py n [first last]     needs DEGREE30 and H33_WORK, see ../elem.py"""
import sys,os,time,shutil,inspect,textwrap,pickle; from array import array; from collections import defaultdict,Counter; from itertools import permutations
n=int(sys.argv[1]); c=n-9; HERE=os.path.dirname(os.path.abspath(__file__)); ELEM=os.path.dirname(HERE); WORK=os.path.abspath(os.environ['H33_WORK'])+f'/size{n}'
shutil.rmtree(WORK,ignore_errors=True); shutil.copytree(os.environ['DEGREE30'],WORK+'/deg',ignore=shutil.ignore_patterns('__pycache__'))
def sub(f,*pairs):
    f=WORK+'/'+f; t=open(f).read()
    for a,b in pairs: assert t.count(a)==1,(f,a,t.count(a)); t=t.replace(a,b)
    open(f,'w').write(t)
sub('deg/model.py',("left = self.context_sizes[a] - c.count(a) - sum(counts[a])",f"left = {n} - c.count(a) - sum(counts[a])"),("if l+r-m <= self.context_sizes[a]-c.count(a)",f"if l+r-m <= {n}-c.count(a)"))
sub('deg/swapped.py',("10 * (10 - d[dest])",f"10 * ({n} - d[dest])"))
sub('deg/variance19.py',("11 - sum(d),",f"{n+1} - sum(d),"))
sub('deg/adjacent_mass.py',("90 * (2 * k - 1) * m[i] - 81 * mm[i] - 100 * k * (k - 1) * r[i]",f"90 * (2 * k - {c}) * m[i] - 81 * mm[i] - 100 * k * (k - {c}) * r[i]"),("9 * T - 10 * (k - 1) * R",f"9 * T - 10 * (k - {c}) * R"),("for a1 in (h, h - 1):",f"for a1 in (h, h - {c}):"))
sub('deg/d19.py',("s.pos.append(100 * r - 90 * t - defect[d])",f"s.pos.append({c} * (100 * r - 90 * t) - defect[d])"),("20 * s.one - 3 * total(defect.values())",f"{c*c} * 20 * s.one - 3 * total(defect.values())"))
sub('deg/incidence.py',("residual = {z: 10 * r[z] - 9 * t[z] for z in G}",f"residual = {{z: {c} * (10 * r[z] - 9 * t[z]) for z in G}}"))
sub('deg/incidence_projection.py',("100 * (1 - m) * r[z] + 10 * (8 + m) * T[i][i]",f"100 * ({c} - m) * r[z] + 10 * ({9-c} + m) * T[i][i]"))
sub('deg/rootwords.py',("dim=False, max_size=10)",f"dim=False, max_size={n})"))
sub('deg/marginals.py',("cap = 10 - (p.degree(1)[0]",f"cap = {n} - (p.degree(1)[0]"))
sub('deg/pair_charge.py',("grouped(s, N[d], 100 * r[d] - u, 10 * t[d] - v, 100 * q[d] - b, 100 * q[e] - c, False)",f"grouped(s, N[d], {100*c} * r[d] - u, {10*c} * t[d] - v, {100*c} * q[d] - b, {100*c} * q[e] - c, False)"))
for f,pairs in (('elem.py',[("m=n[a][2]; u=10-sum(n[b])",f"m=n[a][2]; u={n}-sum(n[b])"),("    a,b=sorted(d); T={","    return 10,9\n    a,b=sorted(d); T={")]),('../refine.py',[])):
    shutil.copy(ELEM+'/'+f,WORK); sub(os.path.basename(f),*pairs)
os.environ['DEGREE30']=WORK+'/deg'; sys.path[:0]=[WORK,HERE,ELEM]
import numpy as np, elem,projections,red,evalmodel as V; from red import *; from formal import rows; from model import total; red.H=''
src=inspect.getsource(projections.Projected.profile); a=src.index("        if c[1] == 0:"); b=src.index("        key = (c, edges, counts)"); ns=dict(projections.__dict__); import textwrap; exec(textwrap.dedent(src[:a]+src[b:]),ns); free=ns['profile']; old=elem.Projected.profile
def types(ctx,adj):
    out=set(); D=set()
    for q in permutations(range(3)):
        X=[ctx[a] for a in q]
        for i in X[0]:
            D.add(tuple(int(adj[i,X[a]].sum()) for a in (1,2)))
            for dest in (0,1):
                for j in X[dest]:
                    if i!=j: out.add(((0,dest),((0,1),) if adj[i,j] else (),tuple(tuple(sum(1 for y in Y if y not in(i,j) and int(adj[i,y])+2*int(adj[j,y])==k) for k in(1,2,3)) for Y in X)))
    return out,D
def build(ctx,adj,name):
    T,D=types(ctx,adj)
    class Test(elem.Elem):
        def possible(self,c,edge,n,d,e): return (c,((0,1),) if edge else (),n) in T
    keep=elem.Elem; elem.Elem=Test; projections.Projected.profile=free
    try: s=elem.problem(sorted(D),False)
    finally: elem.Elem=keep; projections.Projected.profile=old
    def rows(rs):
        p,j,v=array('q',[0]),array('i'),array('d')
        for r in rs:
            for i,c in r.items():
                if c: j.append(i); v.append(float(c))
            p.append(len(j))
        return np.array(p),np.array(j,dtype=np.int32),np.array(v)
    A={}
    for n,rs in (('eq',s.eq),('pos',s.pos),('blk',(b[i][j] for b in s.blocks for j in range(len(b)) for i in range(j+1))),('base',s.base)): A[n+'_p'],A[n+'_j'],A[n+'_v']=rows(rs)
    np.savez(name+'.npz',sizes=np.array([len(b) for b in s.blocks]),**A); from coupled import pair_names; lab={}
    for p in s.pairs.values():
        if p.r and not p.edges: lab[p.colours[1],pair_names(p,p.colours[1])[0]]=next(iter(p.r))
    pickle.dump(dict(ids=s.ids,pairs={k:(next(iter(p.r)),p.degree(0),p.degree(1)) for k,p in s.pairs.items() if p.r},labels=lab,tags=dict(eq=[elem.line(t) for t in s.eq.tags],pos=[elem.line(t) for t in s.pos.tags],blk=[elem.line(t) for t in s.blocks.tags])),open(name+'.pkl','wb'),protocol=4)
    R,C,W,L=[],[],[],[]
    for d in sorted({p.degree() for p in s.rows(0)}):
        rw=list(s.rows(0,d)); g=[[[0],[1],p.neighbours(1),p.neighbours(2),p.proj(0,1),p.proj(0,2)] for p in rw]
        for a in range(6):
            for b in range(a,6):
                f={j:c for j,c in total(p.inner(x[a],x[b]) for p,x in zip(rw,g)).items() if c}
                if f: R+=[len(L)]*len(f); C+=list(f); W+=[float(c) for c in f.values()]; L.append((d,a,b))
    sparse.save_npz(WORK+'/leads.npz',sparse.csr_matrix((W,(R,C)),shape=(len(L),len(s.ids)))); pickle.dump(L,open(WORK+'/leads.pkl','wb')); return len(T),len(D)
def totals(m):
    """decomposition of every row into the per-root sums of leads.py (computed over nine partners) and other variables"""
    R=sparse.load_npz(WORK+'/leads.npz').tocsr(); m.lab=pickle.load(open(WORK+'/leads.pkl','rb')); J=np.unique(R.indices); m.R=R; Rj=R[:,J]; G=np.linalg.pinv((Rj@Rj.T).toarray(),rcond=1e-12); print('forms',R.shape[0],'rank',np.linalg.matrix_rank((Rj@Rj.T).toarray())); m.corr={}
    for n,A in (('eq',m.E),('pos',m.P),('blk',m.B)):
        X=A[:,J].tocsr(); X.eliminate_zeros(); Y=(X@Rj.T).tocsr(); idx=np.flatnonzero(np.diff(Y.indptr)); out=sparse.lil_matrix((A.shape[0],R.shape[0])); part=0; rr=[];cc=[];vv=[]
        for a in range(0,len(idx),2000):
            b=idx[a:a+2000]; C=Y[b].toarray()@G; C[abs(C)<1e-9]=0; D=X[b]-sparse.csr_matrix(C)@Rj; D=np.asarray(abs(D).max(axis=1).todense()).ravel(); bad=D>1e-7*np.maximum(1,np.asarray(abs(X[b]).max(axis=1).todense()).ravel()); part+=bad.sum(); C[bad]=0; r,c=np.nonzero(C); rr+=b[r].tolist(); cc+=c.tolist(); vv+=C[r,c].tolist()
        m.corr[n]=sparse.csr_matrix((vv,(rr,cc)),shape=(A.shape[0],R.shape[0])); print(n,'rows with these forms',len(np.unique(rr)),'rows with partial sums, not corrected',int(part))
def truth(c,m):
    from itertools import permutations; w=np.zeros(len(m.lab)); at={q:k for k,q in enumerate(m.lab)}
    for q in permutations(range(3)):
        A,B,C=[c.ctx[a] for a in q]
        for i in A:
            f=c.I[i]; NB,NC=[c.I[[y for y in Y if c.adj[i,y]]].sum(0) for Y in (B,C)]; d=tuple(int(c.adj[i,Y].sum()) for Y in (B,C)); V_=np.array([c.psi,f,NB,NC,c.P[q[1]]@f,c.P[q[2]]@f]); G=10*np.real(V_.conj()@c.F@V_.T)/60
            for a in range(6):
                for b in range(a,6):
                    if (d,a,b) in at: w[at[d,a,b]]+=G[a,b]
                    else: assert abs(G[a,b])<1e-12
    return w
def report(m,ctx,F,reps,label):
    ok=rows(m); a=(abs(F)>1e-12)&~np.eye(len(F),dtype=bool); c=V.Config(ctx,a,F); print('\n==',label,[len(x) for x in ctx],'row sums %.0e'%max(abs(F[:,Y].sum(1)-np.diag(F)).max() for Y in ctx),'lowest eigenvalue %.0e'%np.linalg.eigvalsh(F)[0],'max p %.4f'%np.diag(F).max())
    vals,freq,miss=V.evaluate(c,m.ids,reps); un=[q for q in freq if q not in m.pairs]; print('types',len(freq),'not in the list',len(un),'weight outside %.3f'%(sum(freq[q] for q in un)/sum(freq.values())),un[:3],'values without variable',len(miss),miss[:3]); x=np.zeros(m.n); x[list(vals)]=list(vals.values()); x[0]=1; out={}; dl=truth(c,m)-m.R@x; add={k:m.corr[k]@dl for k in m.corr}
    for n,A in (('eq',m.E),('pos',m.P)):
        e=A@x+add[n]; s=abs(A)@abs(x); W=defaultdict(lambda:[0,0,1])
        for i in np.flatnonzero(s>1e-9):
            if n=='pos' and not ok[1][i]: continue
            g=m.tags[n][i]; q=e[i]/s[i]; q=-abs(q) if n=='eq' else q; W[g][0]+=1; W[g][1]+=q<-1e-9; W[g][2]=min(W[g][2],q)
        out[n]=dict(W)
    y=m.B@x+add['blk']; W=defaultdict(lambda:[0,0,1])
    for b in range(len(m.sizes)):
        if not ok[2][b]: continue
        z=int(m.sizes[b]); M=np.zeros((z,z)); iu=np.tril_indices(z); M[iu]=y[m.off[b]:m.off[b+1]]; M[iu[1],iu[0]]=M[iu]; h=abs(M).max()
        if h<1e-9: continue
        w=np.linalg.eigvalsh(M/h)[0]; g=m.tags['blk'][b]; W[g][0]+=1; W[g][1]+=w<-1e-9; W[g][2]=min(W[g][2],w)
    out['blk']=dict(W)
    for n in out:
        good=[g for g,v in out[n].items() if v[1]==0]; bad=[(g,v) for g,v in out[n].items() if v[1]]
        print(n,': conditions that hold in all',sum(v[0] for v in out[n].values()),'nonzero rows:',len(good)); print('   ',' '.join(sorted(good))); print('   violated:'); [print('      %-42s %d of %d, worst %+.3f'%(g,v[1],v[0],v[2])) for g,v in sorted(bad)]
    return out
def run(ctx,F,label):
    adj=(abs(F)>1e-10)&~np.eye(len(F),dtype=bool); nt=build(ctx,adj,WORK+'/model'); m=red.load(WORK+'/model'); totals(m); V.WORDS.clear(); V.setup(m.ids); reps={q[0] for q in m.ids if isinstance(q,tuple) and q and isinstance(q[0],tuple)}; print(label,'types and classes',nt); return report(m,ctx,F,reps,label)
if __name__=='__main__':
    sys.path.insert(0,os.path.join(ELEM,'../../round3/verify-d20')); import rlz; from pair_intersection import h33,blowup
    H=h33(); L=[H]+[blowup(x) for x in('point-C','point-B','B-C')]+rlz.extra_realizations(); a,b=[int(x) for x in sys.argv[2:4]] if len(sys.argv)>3 else (0,len(L)); fail=defaultdict(set); good=defaultdict(set); N=Counter()
    for q in range(a,min(b,len(L))):
        R=L[q]; G=R.V.conj().T@R.V; s_=R.V.conj().T@R.psi; F=np.diag(np.conj(s_))@G@np.diag(s_); F=np.diag(s_)@G@np.diag(np.conj(s_)) if abs(F.sum()-9)>1e-6 else F; ctx=[list(x) for x in R.I]
        if np.real(np.diag(F)).min()<1e-9: print(q,R.name,'has events of probability zero, skipped'); continue
        if max(map(len,ctx))>n: print(q,R.name,'has a larger context, skipped'); continue
        for k,W in run(ctx,F,'%d %s'%(q,R.name)).items():
            for g,v in W.items(): N[k]+=v[0]; (fail if v[1] else good)[k].add(g)
        sys.stdout.flush()
    print('\nSUMMARY n =',n,'nonzero rows',dict(N))
    for k,name in (('pos','inequalities'),('blk','Gram blocks')): print(name,': lines that hold everywhere',len(good[k]-fail[k]),', lines that fail:',sorted(fail[k]))
