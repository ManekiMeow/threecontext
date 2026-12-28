"""Own witnesses for the remaining inequalities and Gram blocks of the four parts (the lines without a test in own.py).  Vectors are coefficient vectors over the thirty unit vectors g_k with Gram matrix O.
usage as own.py: own2.py leaf SEEDS | stored FROM TO | walk FILE"""
from own import *
from math import comb
from exact_caps import best
def words(n):
    out=[['']]
    for _ in range(n): out.append([a+w for w in out[-1] for a in 'abc' if w[:1]!=a and (w or a!='a')])
    return [w for l in out for w in l]
W15,W7=words(3),words(2)
def tag(n):                      # class of a pair of names: (frequency entry?, root)
    return n
def run(o,t,x):
    M=t.M; O=o.O; n=30; s=o.s; T=o.T; sc=1/60
    A107,A134,A120=DD((6,6)),DD((5,5)),DD((5,5)); A136=defaultdict(lambda:[np.zeros((k,k)) for k in (15,7,3,2,2,2)]); I163,I164,I58=[defaultdict(float) for _ in range(3)]; A64=np.zeros((5,5)); A72={1:np.zeros((2,2)),-1:np.zeros((2,2))}; A79=np.zeros((3,3))
    A102=defaultdict(list); A103,A104,A124=DD((9,9)),DD((8,8)),DD((2,2)); A77=defaultdict(list); I28=defaultdict(float); A30=DD((2,2)); I35=DD(2); A57=DD((4,4)); I60=DD(2); I63=defaultdict(float); I80=defaultdict(float); I85,I90=defaultdict(float),defaultdict(float); A101={}
    I93=defaultdict(float); I102=DD(2); I103=DD((2,2)); leaves=[min(o.deg[i,a] for a in range(3) if a!=i//10)==1 for i in range(30)]
    G=lambda V:(np.array(V).conj()@O@np.array(V).T)           # Gram matrix <v_a|v_b> of a list of coefficient vectors
    e=np.eye(30,dtype=complex); clip=lambda d:tuple(min(4,max(3,int(a))) for a in d)
    for q in o.orders():
        A,B,C=q; P={l:o.D[a]@O for l,a in zip('abc',q)}; F=P['a']+P['b']+P['c']; psi=o.D[A]@s.astype(complex)
        Sop=lambda v:2*F@v-3*v-3*psi*(psi.conj()@O@v)
        def app(w,v):
            for c in w[::-1]: v=P[c]@v
            return v
        for i in o.ctx[A]:
            d=(int(o.deg[i,B]),int(o.deg[i,C])); r=d[::-1]; NB,NC=o.N(i,B),o.N(i,C); g=e[i]; u,v=P['b']@g,P['c']@g; z,w=P['c']@u,P['b']@v; U,V=u-P['a']@u,v-P['a']@v; pi=o.p[i]; f=g*s[i]; dl=1-9*pi
            nb,mc=sum(e[y]*s[y] for y in NB),sum(e[y]*s[y] for y in NC); PN=np.zeros((30,30)); PN[NB+NC,NB+NC]=1; PN=PN@O
            ps=s[i]*psi
            if d<=r:
                V6=[a-PN@a for a in (g,ps,U,V,z,w)]; A107[d]+=10*sc*G(V6).real
                L=[app(a,g) for a in W15]; A136[d][0]+=10*sc*(G(L).real-pi)
                L=[app(a,g) for a in W7]; H=np.array(L).conj()@O@F@np.array(L).T; A136[d][1]+=200*sc*(41/20*G(L)-H+19/20*pi).real
                for k,wl in ((2,('','ab','ac')),(3,('b','bc')),(4,('c','cb'))): L=[app(a,g) for a in wl]; A136[d][k]+=10*sc*(G(L)-pi-G([Sop(a) for a in L])).real
                A136[d][5]+=sc*(sum(d)*G([u,v])-G([Sop(u),Sop(v)])-9*pi).real
            A134[d]+=10*sc*G([a-P['b']@a for a in (g,v,U,V,z)]).real
            Su,Sw=Sop(u),Sop(w); nn=lambda a:(a.conj()@O@a).real
            I163[d]+=sc*(d[0]*nn(u)-nn(Su)-9*pi); I164[d]+=sc*((10-d[0])*nn(w)-nn(Sw)-9*pi)
            Sg=Sop(g)
            for j in o.ctx[B]:
                if o.adj[i,j]: continue
                c=[O[j]@a for a in (w,ps,U,V,z)]; A120[d]+=10*sc*np.outer(np.conj(c),c).real; k=sum(bool(o.adj[i,y] and o.adj[j,y]) for y in o.ctx[C])
                I58[d]+=10*sc*(dl*(1-9*o.p[j])-abs(Sop(e[j]).conj()@O@Sg)**2); c=[c[0],c[1],c[2],c[3]+c[4],k*s[i]*s[j]]; A64+=10*sc*np.outer(np.conj(c),c).real
            for sg in (1,-1):
                X=nb+sg*mc; X=X-P['a']@X; Z=U+sg*V; A72[sg]+=5*sc*(G([X,3*s[i]*Z]).real+np.diag([0,dl*nn(Z)]))
            X=nb+mc; X=X-P['a']@X; A79+=100*sc*G([X,f-pi*psi,Sop(f)]).real
            W9=[f,nb,mc,P['b']@f,P['c']@f,P['c']@nb,P['b']@mc,P['c']@P['b']@f,P['b']@P['c']@f]
            if d<=r:
                AW=[P['a']@a for a in W9]; A102[d].append((AW,{})); A103[d]+=100*sc*G([a-psi*(psi.conj()@O@a) for a in AW]).real; A104[d]+=10*sc*G([a-b for a,b in list(zip(W9,AW))[1:]]).real
                for j in o.ctx[A]:
                    if j==i: continue
                    key=tuple(min(2,sum(bool(o.adj[i,y] and o.adj[j,y]) for y in o.ctx[a])) for a in (B,C))+(int(o.deg[j,B]),int(o.deg[j,C])); D=A102[d][-1][1]; D[key]=D.get(key,0)+e[j]*s[j]
            L=[nb,P['b']@f]; h=[psi.conj()@O@a for a in L]; A124[d]+=100*sc*(G(L)-np.outer(np.conj(h),h)-G([Sop(a) for a in L])).real
            for dest,Y in ((0,A),(1,B)):
                for j in o.ctx[Y]:
                    if j==i: continue
                    m=[sum(bool(o.adj[i,y] and o.adj[j,y]) for y in o.ctx[a]) for a in ((B,C) if dest==0 else (C,))]; key=(dest,((int(o.deg[j,B]),int(o.deg[j,C])) if dest==0 else (0,int(o.deg[j,C])),tuple(m),clip(d))); c=[s[j]]+[O[j]@a for a in ((nb,mc) if dest==0 else (mc,))]
                    A77[key].append((1/540 if dest==0 else 1/600,c))
            a,b=elem.cap(d); xx=[10*s[i]*s[j]*O[i,j] for j in NB]; Di=d[0]*sum(abs(c)**2 for c in xx)-T[i]**2; I35[d]+=sc*np.array([Di,(a-b*T[i])*Di/T[i]])
            zs=[defaultdict(float),defaultdict(float)]; z2=defaultdict(float)
            for j in NB:
                h=(int(o.deg[j,A]),int(o.deg[j,C])); zz=o.z[i,j]; I28[d,h]+=(a-b*T[i])*T[j]*zz/600
                if d<=h: c=np.array([1,10*s[i]*s[j]*O[i,j]]); A30[d,h]+=np.outer(c.conj(),c).real/600; c=np.array([1,T[i],T[j],zz]); A57[d,h]+=np.outer(c,c)/600; I60[d,h]+=np.array([T[i]*(10-9*T[i]),T[j]*(10-9*T[j])])/600; I63[d,h]+=zz*(1-zz)/600
                k=wname(*h); zs[0][k]+=zz; z2[k]+=zz**2
            for j in NC: zs[1][wname(int(o.deg[j,A]),int(o.deg[j,B]))]+=o.z[i,j]
            tot=sum(zs[0].values())+sum(zs[1].values())
            for a in range(5):
                I85[d,a]+=sc*zs[0][a]*(1-tot); I90[d,a]+=sc*(zs[0][a]**2-z2[a])
                for b in range(5): I80[d,a,b,False]+=sc*zs[0][a]*zs[0][b]; I80[d,a,b,True]+=sc*zs[0][a]*zs[1][b]
            A101.setdefault(d,[]).append((T[i],zs))
            far=[j for j in o.ctx[A] if j!=i and not (o.adj[i]&o.adj[j]).any()]; I93[d]+=sc*(10-9*T[i]-sum(T[j] for j in far))
            I102[d]+=sc*(1-sum(leaves[j] for j in o.ctx[A] if j!=i))*np.array([1,T[i]]); I103[d]+=sc*np.outer([1,T[i]],[1-sum(leaves[j] for j in o.ctx[B]),1-sum(leaves[j] for j in o.ctx[C])])
    J='edge_commutator.py:build:'; R=lambda k,l:M.rows(k,l)
    for l,D in (('107',A107),('120',A120),('134',A134)):
        for r in R('G',J+l): t.cmp('G edge_commutator '+l,r,x,D[r.loc['d']],r.loc['d'])
    cnt=Counter()
    for r in R('G','rootwords.py:matrix:136'): d=r.loc['d']; k=cnt[d]; cnt[d]+=1; t.cmp('G rootwords 136 (%s)'%'PF123N'[k],r,x,A136[d][k] if d in A136 else np.zeros((len(r.form),)*2),(d,k))
    assert set(cnt.values())=={6}
    for r in R('I','rootwords.py:root:163'): t.cmp('I rootwords 163',r,x,I163[r.loc['o']],r.loc['o'])
    for r in R('I','rootwords.py:root:164'): t.cmp('I rootwords 164',r,x,I164[r.loc['o']],r.loc['o'])
    for r in R('I','incidence.py:apply:58'): t.cmp('I incidence 58',r,x,I58[r.loc['h']],r.loc['h'])
    t.cmp('G incidence 64',R('G','incidence.py:apply:64')[0],x,A64,'all'); t.cmp('G incidence 79',R('G','incidence.py:apply:79')[0],x,A79,'all')
    for r in R('G','incidence.py:apply:72'): t.cmp('G incidence 72',r,x,A72[r.loc['z']],r.loc['z'])
    J='incidence_projection.py:build_degree:'
    for r in R('G',J+'103'): t.cmp('G incidence_projection 103',r,x,A103[r.loc['h']],r.loc['h'])
    for r in R('G',J+'104'): t.cmp('G incidence_projection 104',r,x,A104[r.loc['h']],r.loc['h'])
    for r in R('G',J+'124'): t.cmp('G incidence_projection 124',r,x,A124[r.loc['z']],r.loc['z'])
    for r in R('G',J+'102'):
        d=r.loc['h']; N=len(r.form); cols=[]
        for c in range(9,N):
            Q=set()
            for nm in M.names(r.form[c][c]):
                m=nm[0][2]; k=nm[1]                                   # mass of root k of the stored orientation: (min(2,k_B),min(2,k_C),degrees of that root); B and C may be exchanged
                Q.add((min(2,m[1][2]),min(2,m[2][2]),m[1][k]+m[1][2],m[2][k]+m[2][2]))
            cols.append(Q)
        L=A102.get(d,[]); keys=sorted({k for a in L for k in a[1]}); val=M.value(r,x); zero=np.zeros(30,complex); assign={}
        for k in keys:
            c=[j for j,Q in enumerate(cols) if k in Q or (k[1],k[0],k[3],k[2]) in Q]; mass=10*sc*sum((a[1][k].conj()@O@a[1][k]).real for a in L if k in a[1]); c=[j for j in c if j not in assign.values() and abs(val[9+j,9+j]-mass)<1e-9]; assert c,(d,k); assign[k]=c[0] if len(c)==1 else min(c,key=lambda j:abs(val[:9,9+j]-10*sc*sum((np.array([w.conj()@O@a[1][k] for w in a[0]])).real for a in L if k in a[1])).max())
        w=np.zeros((N,N))
        for AW,D in L: w+=10*sc*G(AW+[D.get(next((k for k in keys if assign[k]==j),None),zero) for j in range(N-9)]).real
        t.cmp('G incidence_projection 102',r,x,w,d)
    for r in R('G','swapped.py:apply:77'):
        k=(r.loc['dest'],r.loc['key']); L=A77.get(k,[]); ids=list(r.loc['ids']); w=sum((10*N*np.outer(np.conj(c),c).real for N,c in L),np.zeros((3-k[0],)*2)); t.cmp('G swapped 77',r,x,w[np.ix_(ids,ids)],k)
        rest=[j for j in range(3-k[0]) if j not in ids]; assert abs(w[rest]).max(initial=0)<1e-9
    typ=lambda p:(lambda c:((c[1][0]+1,c[2][0]+c[2][2]),(c[0][1]+1,c[2][1]+c[2][2])))(eval(p.split('counts=')[1]))
    for r in R('I','pathcov.py:apply:28'): d,h=typ(r.loc['p']); t.cmp('I pathcov 28',r,x,I28[d,h],(d,h))
    for r in R('G','pathcov.py:apply:30'): d,h=typ(r.loc['p']); t.cmp('G pathcov 30',r,x,A30[d,h],(d,h))
    for k,r in enumerate(R('I','pathcov.py:apply:35')): t.cmp('I pathcov 35',r,x,I35[r.loc['d']][k%2],(r.loc['d'],k%2))
    for r in R('G','wedges.py:apply:57'): t.cmp('G wedges 57',r,x,A57[r.loc['d'],r.loc['e']],(r.loc['d'],r.loc['e']))
    for k,r in enumerate(R('I','wedges.py:apply:60')): t.cmp('I wedges 60',r,x,I60[r.loc['d'],r.loc['e']][k%2],(r.loc['d'],r.loc['e'],k%2))
    for r in R('I','wedges.py:apply:63'): t.cmp('I wedges 63',r,x,I63[r.loc['d'],r.loc['e']],(r.loc['d'],r.loc['e']))
    for r in R('I','wedges.py:apply:80'): k=(r.loc['d'],r.loc['a'],r.loc['b'],r.loc['cross']); t.cmp('I wedges 80',r,x,I80[k],k)
    for r in R('I','wedges.py:apply:85'): k=(r.loc['d'],r.loc['a']); t.cmp('I wedges 85',r,x,I85[k],k)
    for r in R('I','wedges.py:apply:90'): k=(r.loc['d'],r.loc['a']); t.cmp('I wedges 90',r,x,I90[k],k)
    for r in R('G','wedges.py:apply:101'):
        w=np.zeros((len(r.form),)*2); D=r.loc['d']; L=r.loc['L']
        for Ti,zs in A101.get(D,[]): v=np.array([1,Ti]+[zs[side][a] for _,a,side in L]); w+=sc*np.outer(v,v)
        t.cmp('G wedges 101',r,x,w,D)
    for r in R('I','elem.py:build:93'): t.cmp('I elem 93',r,x,I93[r.loc['d']],r.loc['d'])
    for k,r in enumerate(R('I','elem.py:counts:102')): t.cmp('I elem 102',r,x,I102[r.loc['d']][k%2],(r.loc['d'],k%2))
    for k,r in enumerate(R('I','elem.py:counts:103')): t.cmp('I elem 103',r,x,I103[r.loc['d']][k%4//2,k%2],(r.loc['d'],k%4))
    t.cmp('I elem 110',R('I','elem.py:problem:110')[0],x,sum(leaves)-1,'all')
def coefficients(M):
    """elem.py 75, 81, 84, 87: every row has the coefficients of the statement and its type satisfies the hypothesis (exact)"""
    n=Counter(); inv=M.names
    def deg(c,e,k): return [tuple(k[a][i]+k[a][2]+int(bool(e) and c[1-i]==a) for a in range(3) if a!=c[i]) for i in (0,1)]
    for r in M.rows('I','elem.py:profile:75'):
        f=inv(r.form); q={a[0] for a in f}; assert len(q)==1; q=q.pop(); k=q[2]; assert q[0]==(0,0) and any(min(k[a][0],k[a][1])==0 for a in (1,2)); g={a[1]:c for a,c in f.items()}; assert g=={'r':16,0:-9,1:-9} or g=={'r':16,0:-18}; n[75]+=1
    for r in M.rows('I','elem.py:profile:81'):
        f=inv(r.form); q={a[0] for a in f}; assert len(q)==1; q=q.pop(); k=q[2]; lab=sorted((a,h) for a in range(3) for h in (1,2,3) if k[a][h-1]); d=[a for a in f if a[1]!='r']; assert len(d)==1 and d[0][1]==d[0][2]; a,h=lab[d[0][1]-3]; assert h==3
        m=k[a][2]; u=10-sum(k[3-a]); need=max(0,m-sum(comb(u,j) for j in range(3,u+1))); c=(f[q,'r'],f[d[0]]); assert need>0 and (c==(150*m-10*need,-135) and u>=2 or u==1 and c==(250*m-160,-225)),(q,c,m,u,need); n[81,u]+=1
    for r in M.rows('I','elem.py:profile:84'):
        f=inv(r.form); q={a[0] for a in f}; assert len(q)==1; q=q.pop(); D=deg(*q); lx=[i for i in (0,1) if D[i][0]==1]; assert q[1] and lx; g={a[1]:c for a,c in f.items()}; assert any(g in ({'r':10,i:-4,1-i:-9},{'r':128,i:-125,1-i:-99}) for i in lx); n[84]+=1
    for r in M.rows('I','elem.py:profile:87'):
        f=inv(r.form); q={a[0] for a in f}; assert len(q)==1; q=q.pop(); D=deg(*q); i=[a[1] for a in f if a[1]!='r']; assert len(i)==1; i=i[0]; ratio=Fraction(f[q,'r'],-f[q,i]); dd=tuple(sorted(D[i])); true=best(*dd)*10; true=min(true,Fraction(2,5)) if dd[0]==1 else true; assert ratio>=true and (ratio==true),(dd,ratio,true); n[87]+=1
    print('coefficients exact:',dict(n))
if __name__=='__main__':
    from fractions import Fraction
    M=Model(); t=Test(M); t0=time.time(); D=set(); num=0; coefficients(M)
    for name,c in configs(sys.argv[1:]):
        o=Own(c); x=M.x(c); num+=1; D|={(int(o.deg[i,a]),int(o.deg[i,b])) for A in range(3) for i in o.ctx[A] for a in range(3) for b in range(3) if len({a,b,A})==3}
        run(o,t,x)
        if time.time()-t0>85: break
    for l in sorted(t.err): print('%-32s nonzero (row,class) %4d  largest %9.3g  relative deviation %.1e'%(l,len(t.seen[l]),t.big[l],t.err[l]))
    pickle.dump({l:{a for a,_ in v} for l,v in t.seen.items()},open('seen_%s_%s.pkl'%(os.path.basename(sys.argv[0])[:-3],'_'.join(sys.argv[1:])),'wb'))
    print('configurations',num,'last',name,'ordered degree classes',len(D),'%.0fs'%(time.time()-t0))
