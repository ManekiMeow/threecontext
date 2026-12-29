"""Randomized soundness test of the official functions (checkE.vanish, exclude, interval, check) on small models with a KNOWN solution x.
Every model is feasible, so (1) x_j=0 for every j in vanish(), (2) lo_j <= ONE x_j <= hi_j, (3) c+e >= ONE * (value of the weighted sum at x) >= 0, for every certificate.
In particular no certificate may be accepted.  Half of the variables are pinned by rows, so that e is tight and a wrong factor in the final sum is noticed.
usage: fuzz.py N [mutant]   mutant: one of the deliberately broken versions of checkE.py, to see that the test notices them"""
import sys,random; from fractions import Fraction as F
import official as O; import elem
src=open(O.checkE.__file__).read()
MUT={'factor2':('*(1 if a==c else 2)',''),'sign':("assert type(y) is int and (n=='equalities' or y>=0) and","assert type(y) is int and"),'inward':('v=-(rest//c)-1','v=-(rest//c)+1'),'inward2':('v=rest//(-c)+1','v=rest//(-c)-1'),'two unbounded':('if n>1: return 0','if n>2: return 0'),
     'gram bound':('w=isqrt(max(a,0)*max(b,0))+1','w=isqrt(max(a,0)*max(b,0))//2'),'vanish ineq':("(max(g.values())<0 or k!=1 and min(g.values())>0)","(max(g.values())<0 or min(g.values())>0)"),'vanish nonneg':("same=all(j in nn for j in g) and","same="),'diagonal':("if k==2 and all(any(j not in zero for j in cons[x][1]) for x in d): continue","if k==2 and any(any(j not in zero for j in cons[x][1]) for x in d) and 0: continue"),
     'inequality single':('if same or k!=1 and len(g)==1:','if same or len(g)==1:'),'max->min':('max(v*lo[j],v*hi[j])','min(v*lo[j],v*hi[j])'),'exclude':("assert 0 not in out and all(res[j]<0 and j in nn for j in out); return out","return {j for j in out if res[j]<0}"),'refused':("used=lambda tags,i:line(tags[i]) not in UNCHECKED","used=lambda tags,i:True")}
def load(mutant=None):
    s=src
    if mutant: a,b=MUT[mutant]; assert s.count(a)>=1,a; s=s.replace(a,b)
    m=type(sys)('checkE_'+(mutant or 'original').replace(' ','_')); exec(compile(s.split("if __name__=='__main__':")[0],'checkE','exec'),m.__dict__); return m
def toy(R):
    """random feasible model: returns stub, keep, x"""
    n=R.randint(6,14); nf=R.randint(2,5); den=R.choice([1,2,3,4,6]); x=[F(1)]; s=O.Stub(); s.ids={('moment',(),(),()):0}; s.pairs={}; s.one={0:1}; keep=set(); cls=[((2,2),(2,2)),((2,3),(2,2)),((3,3),(2,3)),((2,4),(3,3)),((4,4),(2,2))]
    for j in range(1,nf+1):                       # frequencies: j<=2 edge types, others not
        v=F(0) if R.random()<.45 else F(R.randint(0,den),den); x.append(v); e=j<=2; name=(('t',j),'r'); s.ids[name]=j; d=cls[j-1]; s.pairs['t',j]=O.Pair({j:1},((0,1),) if e else (),d)
        if v or R.random()<.4: keep.add(j)
    for j in range(nf+1,n+1): x.append(F(0) if R.random()<.35 else F(R.randint(-3*den,3*den),den)); s.ids['v',j]=j
    if R.random()<.5:                             # a variable averaged over edges of type 1 or 2
        t=R.randint(1,2); j=n+1; x.append(F(0) if x[t]==0 else F(R.randint(-2*den,2*den),den)); s.ids['four','edge_comm',*cls[t-1],0,2]=j; n+=1
    E,I,G=[],[],[]; val=lambda f:sum(c*x[j] for j,c in f.items())
    def form(target=None,k=None,lo=-4,hi=4,pool=None):
        """integer form with value target (multiple of 1), constant term adjusted"""
        J=R.sample(pool or range(1,n+1),min(k or R.randint(1,4),len(pool or range(n)))); f={j:c*den for j in J for c in [R.randint(lo,hi)] if c}; r=(target if target is not None else 0)-val(f); assert r.denominator==1
        if r: f[0]=int(r)
        return f
    for _ in range(R.randint(2,8)): E.append(form(0))
    for j in range(1,n+1):
        if x[j]==0 and R.random()<.3: E.append({j:R.choice([-1,1,2])})
        if x[j]>=0 and R.random()<.5: I.append({j:R.randint(1,3)})
        if R.random()<.5: a=den; I.append({q:c for q,c in {j:a,0:int(-a*x[j])}.items() if c}); I.append({q:c for q,c in {j:-a,0:int(a*x[j])}.items() if c})     # pinned
        elif R.random()<.7: w=R.randint(0,3); I.append({q:c for q,c in {j:den,0:int(-den*x[j])+w}.items() if c}); I.append({q:c for q,c in {j:-den,0:int(den*x[j])+w}.items() if c})
    zeros=[j for j in range(1,n+1) if x[j]==0]; nonneg=[j for j in range(1,n+1) if x[j]>=0]
    for _ in range(R.randint(1,6)): I.append(form(R.randint(0,3)))
    if len(zeros)>1: I.append({j:-R.randint(1,3) for j in R.sample(zeros,2)}); E.append({j:R.randint(1,3) for j in R.sample(zeros,2)})
    for _ in range(R.randint(1,4)):               # Gram blocks: integer vectors
        z=R.randint(2,4); r=R.randint(1,3); V=[[0]*r if R.random()<.25 else [R.randint(-2,2) for _ in range(r)] for _ in range(z)]; B=[[None]*z for _ in range(z)]
        for a in range(z):
            for b in range(a+1):
                t=sum(p*q for p,q in zip(V[a],V[b])); f=form(t,k=R.randint(1,3)) if t or R.random()<.6 else {}
                if a==b and t==0 and R.random()<.7: f={j:R.randint(1,2) for j in R.sample(zeros,min(len(zeros),R.randint(0,2)))}
                B[a][b]=B[b][a]=f
        G.append(B)
    s.count=None; fz=[j for j in range(1,nf+1) if x[j]==0 and j in keep]
    if fz and n>nf+1 and R.random()<.8:           # a frequency that vanishes only by adding two rows (part 'counting')
        j=R.choice(fz); u,w=R.sample(range(nf+1,n+1),2); k=int(den*(x[u]-x[w])); a={q:c for q,c in {w:den,u:-den,0:k}.items() if c}; b={q:c for q,c in {j:-1,w:-den,u:den,0:-k}.items() if c}; E.append(a); I.append(b); s.count=(a,b)
    bad={'E':form(1),'I':form(-R.randint(1,3)),'G':[[{0:1},{0:2}],[{0:2},{0:1}]]}      # wrong rows on a refused line
    E.insert(1,bad['E']); I.insert(0,bad['I']); G.append(bad['G']); ref=('fastcancel.py:apply:58',); tag=('a.py:f:1',)
    s.eq=elem.T(E,[ref if f is bad['E'] else tag for f in E]); s.pos=elem.T(I,[ref if f is bad['I'] else tag for f in I]); s.blocks=elem.T(G,[ref if b is bad['G'] else tag for b in G])
    if s.count: s.count=[next(i for i,f in enumerate(L) if f is r) for L,r in zip((E,I),s.count)]
    return s,keep,x,den
def test(C,N,seed=0):
    R=random.Random(seed); count={k:0 for k in ('models','impossible','no bound','checked','zeros','intervals','excluded','tight')}; wrong={}
    def bad(k): wrong[k]=wrong.get(k,0)+1
    for _ in range(N):
        s,keep,x,den=toy(R); count['models']+=1
        try: cons=C.conditions(s); zero=C.vanish(s,cons,keep)
        except AssertionError: bad('vanish: feasible model declared impossible'); continue
        count['zeros']+=len(zero); fr=set(C.frequencies(s).values())
        if any(x[j]!=0 for j in zero): bad('vanish'); continue
        lo,hi=C.interval(cons,zero,fr-zero); count['intervals']+=len(lo)
        if any(lo[j]>C.ONE*x[j] for j in lo) or any(hi[j]<C.ONE*x[j] for j in hi): bad('interval')
        nE,nI=len(s.eq),len(s.pos)
        for _ in range(3):
            q=lambda n,neg:{str(i):R.randint(-5 if neg else 0,5) for i in R.sample(range(n),R.randint(0,min(n,8)))}
            if C.__name__.endswith('sign'): q=lambda n,neg:{str(i):R.randint(-5,5) for i in R.sample(range(n),R.randint(0,min(n,8)))}
            cert=dict(equalities=q(nE,True),nonnegative=q(nI,False),factors={str(b):[[R.randint(-3,3) for _ in range(a+1)] for a in range(len(s.blocks[b]))] for b in R.sample(range(len(s.blocks)),R.randint(0,len(s.blocks)))})
            if R.random()<.9:                     # mostly without the refused rows
                for n,L in (('equalities',s.eq),('nonnegative',s.pos),('factors',s.blocks)): cert[n]={i:y for i,y in cert[n].items() if L.tags[int(i)][0]=='a.py:f:1'}
            if R.random()<.6:
                k={'equalities':{str(s.count[0]):1},'nonnegative':{str(s.count[1]):1}} if s.count and R.random()<.8 else {'equalities':q(nE,True),'nonnegative':q(nI,False)}
                try: ex=C.exclude(s,cons,zero,k)
                except AssertionError: ex=None
                if ex is not None:
                    count['excluded']+=len(ex)
                    if any(x[j]!=0 for j in ex): bad('exclude')
                    cert['counting']=k
            uses=any(s.eq.tags[int(i)][0]!='a.py:f:1' for i in cert['equalities']) or any(s.pos.tags[int(i)][0]!='a.py:f:1' for i in cert['nonnegative']) or any(s.blocks.tags[int(i)][0]!='a.py:f:1' for i in cert['factors'])
            try: c,e,z=C.check(s,cert,keep)
            except AssertionError: count['impossible']+=1; continue
            except KeyError: count['no bound']+=1; continue
            if uses: bad('refused row accepted'); continue
            v=lambda f:sum(a*x[j] for j,a in f.items()); true=sum(y*v(s.eq[int(i)]) for i,y in cert['equalities'].items())+sum(y*v(s.pos[int(i)]) for i,y in cert['nonnegative'].items())
            for i,L in cert['factors'].items():
                b=s.blocks[int(i)]; n=len(b); M=[[v(b[a][d]) for d in range(n)] for a in range(n)]; Lx=[r+[0]*(n-len(r)) for r in L]; true+=sum(Lx[a][k]*M[a][d]*Lx[d][k] for a in range(n) for d in range(n) for k in range(n))
            count['checked']+=1; assert C.__name__.endswith('sign') or true>=0
            if c+e<C.ONE*true: bad('final sum below the true value')
            if c+e<0: bad('CERTIFICATE ACCEPTED FOR A FEASIBLE MODEL')
            if c+e<C.ONE*true+C.ONE//1000: count['tight']+=1
    return count,wrong
if __name__=='__main__':
    N=int(sys.argv[1])
    for mu in ([None] if len(sys.argv)<3 else [None]+list(MUT) if sys.argv[2]=='all' else [sys.argv[2]]): c,w=test(load(mu),N); print('%-18s'%(mu or 'ORIGINAL'),'errors',w or 'none',c if not mu else '',flush=True)
