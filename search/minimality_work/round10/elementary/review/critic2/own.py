"""Own witnesses for the lines trusted least, written from the statements only.  Everything is computed from the overlaps O[i,j]=<g_i|g_j> and s_i=<g_i|psi>.
  W('cb')[k,i] = <g_k|P_C P_B|g_i>, letters a,b,c = contexts of the current order.  usage: own.py leaf SEEDS | stored FROM TO | walk FILE"""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
from itertools import permutations,combinations
from collections import defaultdict
import time
DD=lambda n:defaultdict(lambda:np.zeros(n))
class Own:
    def __init__(o,c):
        o.c=c; F=c.F; o.p=c.p; o.s=np.sqrt(c.p); o.T=10*c.p; o.O=F/np.outer(o.s,o.s); o.z=abs(o.O)**2; o.X=10*F.real; o.Y=10*F.imag; o.adj=c.adj; o.ctx=[list(x) for x in c.ctx]; o.D=[np.diag([float(k in x) for k in range(30)]) for x in o.ctx]
        o.deg=np.array([[c.adj[i,x].sum() for x in o.ctx] for i in range(30)]); o.memo={}
    def orders(o):
        for q in permutations(range(3)): yield q
    def W(o,w,q):
        k=tuple(q['abc'.index(x)] for x in w)
        if k not in o.memo: o.memo[k]=o.O if not k else o.O@o.D[k[0]]@o.W(w[1:],q)
        return o.memo[k]
    def N(o,i,x): return [y for y in o.ctx[x] if o.adj[i,y]]
class Test:
    def __init__(t,M): t.M=M; t.err=Counter(); t.big=Counter(); t.seen=defaultdict(set); t.n=Counter(); t.low={}
    def cmp(t,line,row,x,w,tag=None):
        v=t.M.value(row,x); w=np.array(w,float) if row.kind=='G' else float(w); e=np.abs(v-w).max(); t.err[line]=max(t.err[line],e/(1+np.abs(v).max())); b=np.abs(v).max(); t.big[line]=max(t.big[line],b)
        if e>1e-8*(1+t.M.scale(row,x)): print('DEVIATION',line,row.index,tag,e,b)
        if b>1e-9: t.seen[line].add((row.index,tag))
def gram(rows): R=np.array(rows); return (R.conj().T@R).real
def marginals(o,t,x):
    acc=DD(5)
    for A,B,C in o.orders():
        for i in o.ctx[A]:
            d=(o.deg[i,B],o.deg[i,C])
            for z in o.N(i,B):
                v=np.array([1,o.T[i],o.T[z],o.X[i,z],o.T[i]*o.z[i,z]])/60
                for dest,Y,low in ((0,A,o.deg[z,C]),(1,C,o.deg[z,A])):
                    for j in o.N(z,Y):
                        if j==i: continue
                        cap=10-len(set(o.N(i,C))|set(o.N(j,C))) if dest==0 else 10-o.deg[j,A]
                        assert low<=cap
                        for b in range(low,cap): acc[tuple(map(int,d)),dest,b]+=v
    I=t.M.rows('I','marginals.py:capacity:82'); G=t.M.rows('G','marginals.py:capacity:83'); assert len(I)==4*len(G); keys=set()
    for n,g in enumerate(G):
        k=(g.loc['d'],g.loc['dest'],g.loc['b']); keys.add(k); r,a,w,xx,e=acc[k]
        for h,v in enumerate((r,10*r-9*a,10*r-9*w,a-e)): assert I[4*n+h].loc['b']==k[2]; t.cmp('I marginals 82',I[4*n+h],x,v,(k,h))
        t.cmp('G marginals 83',g,x,[[w,xx],[xx,e]],k)
    assert len(keys)==len(G)
def swapped(o,t,x):
    from math import lcm
    den=lcm(*range(1,11)); com=defaultdict(float); pri=defaultdict(float); nc=Counter()
    for A,B,C in o.orders():
        for j in o.ctx[A]:
            for dest,X in ((0,B),(1,C)):
                Nj=set(o.N(j,X))
                for k in o.ctx[(A,B)[dest]]:
                    if k==j: continue
                    Nk=o.N(k,X); key=(dest,(len(Nk),int(o.deg[k,C])) if dest==0 else (0,len(Nk)))
                    # k in A: ordered degrees (towards X=B, towards C); k in B: only the degree towards X=C
                    for table,I in ((com,[i for i in Nk if i in Nj]),(pri,[i for i in Nk if i not in Nj])):
                        a=[o.O[k,i]*o.s[i] for i in I]
                        if I: table[key]+=den*10/60*sum(abs(u-v)**2 for u,v in combinations(a,2))/len(a)
                        else: table[key]+=0
    for line,table in (('90',com),('91',pri)):
        for r in t.M.rows('I','swapped.py:apply:'+line):
            q=[(n[2],n[3][0]) for n in t.M.names(r.form) if n!=1 and n[:2]==('four','swap')]
            if len(set(q))==1: t.cmp('I swapped '+line,r,x,table[q[0]],q[0])
            else:
                v=t.M.value(r,x); near=min((abs(v-w),k) for k,w in table.items()); nc[line]+=1; assert not q
                t.cmp('I swapped '+line,r,x,table[near[1]] if near[0]<1e-6*(1+abs(v)) else 0,'no name')
def swapped_twice(o,t,x):
    acc=defaultdict(list)
    for A,B,C in o.orders():
        for i in o.ctx[A]:
            d=(int(o.deg[i,B]),int(o.deg[i,C])); Ni=o.N(i,B); S=o.O[:,Ni]@o.s[Ni]; Zb=o.W('b',(A,B,C))[:,i]*o.s[i]
            for k in o.ctx[C]:
                key=None if o.adj[i,k] else (sum(o.adj[k,y] for y in Ni),min(4,int(o.deg[k,B])))
                if key is None: assert abs(S[k])<1e-9>abs(Zb[k])
                else: acc[d].append((key,S[k],Zb[k],o.s[k]))
    for r in t.M.rows('G','swapped_twice.py:apply:42'):
        cols=[]
        for c in range(2,len(r.form)):
            q=set()
            for n in t.M.names(r.form[c][c]):
                m=n[0][2]; q.add((m[2][2],min(4,m[2][n[1]]+m[2][2])))         # n[1]: which root of the stored orientation carries the mass
            assert len(q)==1; cols.append(q.pop())
        assert len(set(cols))==len(cols); V=[]
        for key,a,b,s in acc.get(r.loc['d'],[]): assert key in cols,(key,cols); V.append([a,b]+[s*(key==c) for c in cols])
        t.cmp('G swapped_twice 42',r,x,gram(V)*10/60 if V else np.zeros((len(cols)+2,)*2),r.loc['d'])
def pathcov(o,t,x):
    acc=defaultdict(list); lab=lambda *d:tuple(min(4,int(a)) for a in d); tot=[]
    for A,B,C in o.orders():
        for i in o.ctx[A]:
            for j in o.ctx[B]:
                K=[y for y in o.N(i,C) if o.adj[j,y]]
                if o.adj[i,j]: assert not K; continue
                for y in K: acc[tuple(sorted((lab(o.deg[i,B],o.deg[i,C]),lab(o.deg[j,A],o.deg[j,C])))),len(K)].append([1,o.X[i,y]+o.X[j,y],o.T[y],1j*o.Y[i,y],1j*o.Y[j,y]])
    for r in t.M.rows('G','pathcov.py:apply:63'):
        k=r.loc['key']; V=acc.get(k)
        if not V: t.cmp('G pathcov 63',r,x,np.zeros((3,3)),k); continue
        g=gram(V)/60; w=g[:3,:3].copy(); w[1,1]+=g[3,3]+g[4,4]; t.cmp('G pathcov 63',r,x,w,k)
    for r in t.M.rows('G','pathcov.py:apply:71'): v=t.M.value(r,x); t.cmp('G pathcov 71',r,x,np.zeros((2,2)),'total')
    assert set(acc)<={r.loc['key'] for r in t.M.rows('G','pathcov.py:apply:63')}
def wname(a,b): return 0 if a<=2 else 1 if b<=2 else 2 if (a,b)==(3,3) else 3 if a==3 else 4      # a towards the centre of the path
def wedges(o,t,x):
    from math import lcm
    acc=defaultdict(float); ms=defaultdict(set); rest=defaultdict(float)
    for A,B,C in o.orders():
        for i in o.ctx[A]:
            for dest,X in ((0,B),(1,C)):
                third=C if dest==0 else B
                for j in o.ctx[(A,B)[dest]]:
                    if j==i: continue
                    K=[y for y in o.N(i,X) if o.adj[j,y]]
                    if not K: continue
                    a=wname(o.deg[i,X],o.deg[i,C if dest==0 else B]); b=wname(o.deg[j,X],o.deg[j,C if dest==0 else A])
                    if a>b: continue
                    u=[o.O[i,y]*o.O[y,j] for y in K]; acc[dest,a,b,len(K)]+=(sum(abs(v)**2 for v in u)-abs(sum(u))**2/len(K))/60
    H=[r for r in t.M.rows('I','wedges.py:apply:132')]; E=t.M.rows('E','wedges.py:apply:130')
    for r in H+E:
        k=(r.loc['dest'],r.loc['a'],r.loc['b']); den=r.loc['den']; w=0; used=set()
        for n in t.M.names(r.form):
            if n[:2]==('four','norm'): used.add(n[2][1][1])
        w=den*sum(v for q,v in acc.items() if q[:3]==k); t.cmp(('I wedges 132' if r.kind=='I' else 'E wedges 130'),r,x,w,k)
        if r.kind=='E': t.low['wedges 130']=(k,den,{q[3] for q in acc if q[:3]==k}|t.low.get('wedges 130',(0,0,set()))[2]); 
    assert {q[:3] for q in acc}<={(r.loc['dest'],r.loc['a'],r.loc['b']) for r in H+E}
def edges(o,t,x):
    acc=defaultdict(list)
    for q in o.orders():
        A,B,C=q; ab,c,ac,cb=[o.W(w,q) for w in ('ab','c','ac','cb')]
        for i in o.ctx[A]:
            for j in o.N(i,B):
                d=(int(o.deg[i,B]),int(o.deg[i,C])); h=(int(o.deg[j,A]),int(o.deg[j,C]))
                if d<=h: acc[d,h].append([10*o.O[j,i],10*o.s[i]*o.s[j],10*(o.O[j,i]-ab[j,i]),10*(c[j,i]-ac[j,i]),10*cb[j,i]])
    for r in t.M.rows('G','edge_commutator.py:build:68'):
        k=(r.loc['d'],r.loc['h']); V=acc.get(k); t.cmp('G edge_commutator 68'+(' d=h' if k[0]==k[1] else ''),r,x,gram(V)/600 if V else np.zeros((5,5)),k)
def pairs(o,t,x):
    acc=defaultdict(list); t2=lambda m:min(int(m),2)
    for q in o.orders():
        A,B,C=q; w=[o.W(u,q) for u in ('b','c','cb','bc')]
        for i in o.ctx[A]:
            d=(int(o.deg[i,B]),int(o.deg[i,C]))
            for k in o.ctx[A]:
                if k==i: continue
                mb,mc=[sum(o.adj[k,y] for y in o.N(i,Y)) for Y in (B,C)]
                acc[d].append(((t2(mb),t2(mc),bool(mb==d[0]),bool(mc==d[1])),[u[k,i] for u in w],10*o.s[i]*o.s[k]))
    for r in t.M.rows('G','rootwords.py:pairs:219'):
        cols=[]
        for c in range(4,len(r.form)):
            Q=set()
            for n in t.M.names(r.form[c][c]):                          # ('four','product',(0,((d,e),(m_B,m_C)))): the orientation is lost, so read the key from the entries of the first four rows
                pass
            for h in range(4):
                for n in t.M.names(r.form[h][c]):
                    if isinstance(n[0],tuple) and len(n[0])==3 and n[0][0]==(0,0): m=n[0][2]; Q.add((min(m[1][2],2),min(m[2][2],2),not m[1][0],not m[2][0]))
            cols.append(Q)
        V=[]; d=r.loc['d']; L=acc.get(d,[]); keys=sorted({a[0] for a in L}); val=t.M.value(r,x)
        # assign the classes to the columns by the diagonal value (sum of T_i T_k over the class); classes with equal values are told apart by the first four entries
        G={}
        for key in keys: S=[a for a in L if a[0]==key]; G[key]=np.array([sum((np.conj(a[1][h])*a[2]).real for a in S) for h in range(4)]+[sum(a[2]**2 for a in S)])/60
        free=list(range(4,len(val))); perm={}
        for key,g in G.items():
            j=min(free,key=lambda j:abs(val[:4,j]-g[:4]).max()+abs(val[j,j]-g[4])); free.remove(j); perm[j]=key
        w=np.zeros_like(val); w[:4,:4]=gram([a[1] for a in L])/60 if L else 0
        for j,key in perm.items(): w[:4,j]=w[j,:4]=G[key][:4]; w[j,j]=G[key][4]
        t.cmp('G rootwords 219',r,x,w,d)
def lagrange(c,e,v,o,S):
    """sum_y conj(c_y) e_y * sum_y |v_y|^2 - <sum c_y v_y|sum e_y v_y> = sum over pairs y<y' of <conj-antisymmetrized vectors>"""
    r=0
    for y,u in combinations(range(len(v)),2):
        # vectors  conj(c_y) v_u - conj(c_u) v_y : inner product through the Gram matrix S of the v
        r+=np.conj(e[y]*0+1)*0
        a=[np.conj(c[y]),-np.conj(c[u])]; b=[np.conj(e[y]),-np.conj(e[u])]; I=[u,y]
        # <x_c|x_e> with x_c = sum a v ; the pairing we need is conjugated: sum_y conj(c_y) e_y appears as conj(b) a
        r+=np.conj(sum(np.conj(a[m])*b[n]*S[I[m],I[n]] for m in range(2) for n in range(2)))
    return r
def neighbourhood(o,t,x):
    """rootwords 167 and incidence_projection 130, 131: Cauchy-Schwarz for S on the span of the neighbours, S = 2F-3-3|psi><psi|"""
    acc=defaultdict(float); blk=DD((2,2)); lin=defaultdict(float)
    for q in o.orders():
        A,B,C=q; F2=sum(o.O@o.D[a]@o.O for a in q); F4=sum(o.O@o.D[a]@o.O@o.D[b]@o.O for a in q for b in q); SS=4*F4-12*F2+9*o.O-9*np.outer(o.s,o.s)                       # <g|S^2|g'>
        for i in o.ctx[A]:
            d=(int(o.deg[i,B]),int(o.deg[i,C])); N=o.N(i,B); G=SS[np.ix_(N,N)]; assert abs(np.diag(G)-(1-9*o.p[N])).max()<1e-9
            c=o.O[N,i]; s=o.s[N]; u=lagrange(c,c,N,o,G).real; acc[d]+=10*u/60
            a,b=elem.cap(d); pq=(abs(c)**2).sum()*(1-9*o.p[N]).sum()
            xs=100*lagrange(s,s,N,o,G).real; xy=100*(lagrange(s,c*o.s[i],N,o,G)).real; yy=10*o.T[i]*u
            blk[d]+=np.array([[b*xs,b*xy],[b*xy,b*yy+10*(a-b*o.T[i])*pq]])/60
            K=[y for y in o.ctx[B] if y not in N]; GK=SS[np.ix_(K,K)]; m=len(N); sk=o.s[K]
            # line 131: the same bound for psi - S_B(i), the sum over the other events of B
            lin[d]+=100*((sk**2).sum()*(1-9*sk**2).sum()-(sk@GK@sk).real)/60
    for r in t.M.rows('I','rootwords.py:root:167'):
        k=r.loc['o']; t.cmp('I rootwords 167',r,x,acc[k],(k,r.loc['side']))
    for r in t.M.rows('G','incidence_projection.py:build_degree:130'): k=r.loc['z']; t.cmp('G incidence_projection 130',r,x,blk[k],k)
    for r in t.M.rows('I','incidence_projection.py:build_degree:131'): k=r.loc['z']; t.cmp('I incidence_projection 131',r,x,lin[k],k)
def weighted(o,t,x):
    """incidence_projection 145 and 54"""
    acc=DD((2,5,5)); L=[]
    for q in o.orders():
        A,B,C=q; w=['','b','c','cb','bc']; Pa=o.D[A]
        for i in o.ctx[A]:
            d=(int(o.deg[i,B]),int(o.deg[i,C])); a,b=elem.cap(d); V=np.array([o.W(u,q)[:,i] for u in w]).T                   # <g_k|word g_i>
            g=(V.conj().T@Pa@V).real; full=np.array([[o.W(u[::-1]+v,q)[i,i].real for v in w] for u in w]); f=a-b*o.T[i]                                # f >= 0 by the cap; formal configurations violate it, the identity is what is tested
            acc[d]+=f*np.array([10*(g-o.p[i]),full-g])/60
        ab,c,ac,cb=[o.W(u,q) for u in ('ab','c','ac','cb')]
        for i in o.ctx[A]:
            for j in o.ctx[B]:
                if o.adj[i,j]: assert abs(c[j,i])<1e-9; continue
                m=sum(o.adj[i,k] and o.adj[j,k] for k in o.ctx[C]); s=o.s[i]*o.s[j]; L.append([c[j,i],s,-ab[j,i],c[j,i]-ac[j,i],cb[j,i],m*s])
    for r in t.M.rows('G','incidence_projection.py:build_degree:145'):
        d=r.loc['h']; comp=r.loc['comp']; n=len(r.form); v=acc[d][int(comp)]; t.cmp('G incidence_projection 145',r,x,v[-n:,-n:],(d,comp))
    for r in t.M.rows('G','incidence_projection.py:apply:54'): t.cmp('G incidence_projection 54',r,x,800*gram(L)/60,'all')
TESTS=(marginals,swapped,swapped_twice,pathcov,wedges,edges,pairs,neighbourhood,weighted)
def configs(a):
    if a[0]=='leaf':
        for k in map(int,a[1:]):
            try: c=config(k,leaf=True)
            except ValueError: print('no graph for seed',k); continue
            yield 'leaf %d'%k,c
    elif a[0]=='stored':
        for k in range(int(a[1]),int(a[2])): yield 'stored %d'%k,config(k,file='graphs2.txt')
    elif a[0]=='chosen':
        L=pickle.load(open('chosen.pkl','rb'))
        for k in range(int(a[1]),min(int(a[2]),len(L))):
            try: c=config(1000+k,a=L[k])
            except Exception as e: print('no configuration for graph',k,type(e).__name__,str(e)[:60]); continue
            yield 'chosen %d'%k,c
    else:
        d=pickle.load(open('/tmp/claude-0/s/787916103361/scratchpad/review/incidence/'+a[1],'rb')); seen=set(); n=0
        for q,l in d.items():
            for g in l:
                if g.tobytes() not in seen: seen.add(g.tobytes()); n+=1; yield 'walk %d'%n,config(n,a=g)
if __name__=='__main__':
    M=Model(); t=Test(M); t0=time.time(); D=set(); num=0
    for name,c in configs(sys.argv[1:]):
        o=Own(c); x=M.x(c); num+=1; D|={(int(o.deg[i,a]),int(o.deg[i,b])) for A in range(3) for i in o.ctx[A] for a in range(3) for b in range(3) if len({a,b,A})==3}
        for f in TESTS: f(o,t,x)
        if time.time()-t0>85: break
    for l in sorted(t.err): print('%-32s nonzero (row,class) %4d  largest %9.3g  relative deviation %.1e'%(l,len(t.seen[l]),t.big[l],t.err[l]))
    pickle.dump({l:{a for a,_ in v} for l,v in t.seen.items()},open('seen_%s_%s.pkl'%(os.path.basename(sys.argv[0])[:-3],'_'.join(sys.argv[1:])),'wb'))
    print('configurations',num,'last',name,'ordered degree classes',len(D),t.low,'%.0fs'%(time.time()-t0))
