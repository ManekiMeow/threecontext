"""Rows that belong to a degree class or to everything: compared with E_d of an expression that I write down for ONE root (order, i in X).
Lines d19 63,70,71,73; variance19 32,48,49,57; coupled 57,65,115,117,133,135,143,145,Q; curvature 69,71; pencil 90,91,94,102; adjacent_mass 38,61,62,72,76,78; fastcancel 55."""
from t_types import *
def five(d): return 0 if d[0]<=2 else 1 if d[1]<=2 else 2 if d==(3,3) else 3 if d[0]==3 else 4
def run2(n,M,R,seed=0,cfg=None,only=None,mut=None):
    cfg=cfg or cfg_of(COV[n],seed); x=M.x(cfg); o=O(cfg); t,p=o.t,o.p; dl=1-9*p; E=defaultdict(lambda:defaultdict(lambda:0.0)); roots=list(o.roots()); re=np.real; I=np.eye(30); Rf=2.1*(I-o.J)+3*o.J-o.Fop
    for r in roots:
        d=r.d; a=float(capf(d)); A=E[d]; w=1/60; ti=t[r.i]; psi=o.psi; k,l=d
        def add(key,v): A[key]=A[key]+w*v
        gr=lambda vs,op=None:np.array([[re(o.ip(u,v if op is None else op@v)) for v in vs] for u in vs])
        add('63',100*dl[r.i]*(1-sum(dl[j] for j in r.NY))); rr=1-r.q-r.qq; assert abs(rr-re(o.ip(r.rho,r.rho)))<1e-12
        add('70',(a-ti)*rr); sg=psi-sum(o.f[y] for y in r.NY+r.NZ); add('71',gr([r.rho,-np.sqrt(10*ti)*sg])); add('edges',sum(dl[r.i]*dl[j] for j in r.NY))
        add('v32',ti*(a-ti))
        for s,(K,qq,mm) in enumerate(((k,r.q,r.m),(l,r.qq,r.mm),(11-k-l,rr,10-r.m-r.mm))):
            L=10*K/9; add(('v48',s),9*(a-ti)*(L*qq-ti)); add(('v49',s),9*((L-mm)*np.pad(np.array([[ti*qq,ti],[ti,mm]]),(0,2))+np.outer((0,mm,ti,1),(0,mm,ti,1))+ti*(mm*qq-ti)*np.diag([1,0,0,0])))
        add('v57',gr([ti*r.g,r.u,r.v,r.rho])); y=np.array([1,ti,r.q,r.qq]); add('57',np.outer(y,y)); add('65a',r.q*r.qq); add('65b',r.q*rr); add('65c',r.qq*rr)
        PX=o.P[r.X]; add('143',gr([r.U,r.V])); add('145',200*gr([r.g,r.u,r.v],Rf)); VV=re(o.ip(r.z,r.z)); VW=re(o.ip(r.w,r.w)); XX=re(o.ip(r.z,r.w)); sq=np.sqrt(10*ti); Ge=gr([r.u,r.v,r.rho,r.z,r.w,sq*psi]); add('90',(a-ti)*Ge); add('91',ti*Ge)
        third=sq*(psi-sum(o.f[y0] for y0 in r.NZ)); add('94',gr([r.z,ti*r.z,third])+ti*(a-ti)*VV*np.diag([0,1,0])); add('C',VV); add('X',XX)
        y=np.array([1,ti,r.m,r.mm,r.q,r.qq]); add('61',np.outer(y,y)); add('62a',r.m*r.q-ti); add('62b',r.mm*r.qq-ti); add('62c',rr*(10-r.m-r.mm)-ti)
        add('72',(10*k-9*r.m)*(9*r.m-10*(k-1)))
        for s,W in enumerate((r.q,r.qq,rr)): add(('76',s,0),W*(10*k-9*r.m)); add(('76',s,1),W*(9*r.m-10*(k-1)))
        add('78a',(10*k-9*r.m)*(10*l-9*r.mm)); add('78b',(9*r.m-10*(k-1))*(10*l-9*r.mm)); add('mm',r.m**2); add('mx',r.m*r.mm); add('H',ti*ti)
    Z={'2':np.zeros((2,2)),'3':np.zeros((3,3)),'4':np.zeros((4,4)),'6':np.zeros((6,6))}; val=lambda d,k,sz=None:E[d][k] if d in E else (Z[sz] if sz else 0.0); cd=lambda d:(capf(d).numerator,capf(d).denominator); tot=lambda k:sum(E[d][k] for d in E)
    def rows(kind,line): return [(tuple(r.loc['d']) if 'd' in r.loc else None,r) for r in M.rows(kind,line)]
    from itertools import groupby
    def groups(kind,line): return [(d,[r for _,r in g]) for d,g in groupby(rows(kind,line),key=lambda z:z[0])]
    for d,rs in groups('I','d19.py:apply:63'): R.add('d19:63',val(d,'63'),M.value(rs[0],x),100,(n,d))
    for d,rs in groups('I','d19.py:apply:70'): R.add('d19:70',cd(d)[1]*val(d,'70'),M.value(rs[0],x),cd(d)[1],(n,d)); assert len(rs)==1
    for d,rs in groups('G','d19.py:apply:71'): R.add('d19:71',val(d,'71','2'),M.value(rs[0],x),1,(n,d))
    e=sum(dl[i]*dl[j] for i in range(30) for j in range(i) if o.a[i,j]); row,=M.rows('I','d19.py:apply:73'); R.add('d19:73',10*(2-e),M.value(row,x),10,n)
    for d,rs in groups('I','variance19.py:apply:32'): R.add('variance19:32',cd(d)[1]*val(d,'v32'),M.value(rs[0],x),cd(d)[1],(n,d))
    for kind,line,key,sz in (('I','variance19.py:apply:48','v48',None),('G','variance19.py:apply:49','v49','4')):
        for d,rs in groups(kind,line):
            s=[0,2] if d[0]==d[1] else [0,1,2]; assert len(rs)==len(s)
            for q,row in zip(s,rs): R.add(line.replace('.py:apply',''),val(d,(key,q),sz)*(cd(d)[1] if key=='v48' else 1),M.value(row,x),cd(d)[1] if key=='v48' else 1,(n,d,q))
    for d,rs in groups('G','variance19.py:apply:57'): R.add('variance19:57',val(d,'v57','4'),M.value(rs[0],x),1,(n,d))
    for d,rs in groups('G','coupled.py:apply:57'): R.add('coupled:57',val(d,'57','4'),M.value(rs[0],x),1,(n,d))
    for d,rs in groups('I','coupled.py:apply:65'):
        for k,row in zip(('65a','65b','65c'),rs): R.add('coupled:65',val(d,k),M.value(row,x),1,(n,d,k))
    for d,rs in groups('G','coupled.py:apply:143'): R.add('coupled:143',val(d,'143','2'),M.value(rs[0],x),1,(n,d))
    for d,rs in groups('G','coupled.py:apply:145'): R.add('coupled:145',val(d,'145','3'),M.value(rs[0],x),200,(n,d))
    P=o.P; Q=sum(re(np.trace(P[a]@P[b])) for a in range(3) for b in range(3) if a!=b); row,=M.rows('I','coupled.py:Q:159'); R.add('coupled:Q:159',81-4*Q,M.value(row,x),81,n)
    Fo=o.Fop; Hh=o.S@o.S; row,=M.rows('I','curvature.py:apply:71'); R.add('curvature:71',10*re(np.trace(Fo@Hh@Hh)-sum(np.trace(P[a]@Hh@P[a]@Hh) for a in range(3))),M.value(row,x),1000,n)
    for d,rs in groups('G','pencil.py:apply:90'): R.add('pencil:90',cd(d)[1]*val(d,'90','6'),M.value(rs[0],x),cd(d)[1],(n,d))
    for d,rs in groups('G','pencil.py:apply:91'): R.add('pencil:91',val(d,'91','6'),M.value(rs[0],x),1,(n,d))
    done=set()
    for row in M.rows('G','pencil.py:apply:94'):
        d=tuple(row.loc['d']); d=d if d not in done else d[::-1]; done.add(d); R.add('pencil:94',cd(d)[1]*val(d,'94','3'),M.value(row,x),cd(d)[1],(n,d))
    for d,rs in groups('G','adjacent_mass.py:apply:61'): R.add('adjacent_mass:61',val(d,'61','6'),M.value(rs[0],x),1,(n,d))
    for d,rs in groups('I','adjacent_mass.py:apply:62'):
        for k,row in zip(('62a','62b','62c'),rs): R.add('adjacent_mass:62',val(d,k),M.value(row,x),1,(n,d,k))
    # 72 and 76 : for d and then d reversed
    seen=defaultdict(int)
    for row in M.rows('I','adjacent_mass.py:apply:72'):
        d=tuple(row.loc['d']); q=d if not seen[d] else d[::-1]; seen[d]+=1; R.add('adjacent_mass:72',val(q,'72'),M.value(row,x),100,(n,q))
    seen=defaultdict(int)
    for row in M.rows('I','adjacent_mass.py:apply:76'):
        d=tuple(row.loc['d']); c=seen[d]; seen[d]+=1; q=d if c<6 else d[::-1]; R.add('adjacent_mass:76',val(q,('76',c%6//2,c%2)),M.value(row,x),10,(n,q,c))
    seen=defaultdict(int)
    for row in M.rows('I','adjacent_mass.py:apply:78'):
        d=tuple(row.loc['d']); c=seen[d]; seen[d]+=1; R.add('adjacent_mass:78',val(d,'78a' if c==0 else '78b'),M.value(row,x),100,(n,d,c))
    fast(n,M,R,o,x,mut); return E
def fast(n,M,R,o,x,mut=None):
    """90 [ 9 |P_T(f_i +- f_j)|^2 - 2 (Z-Y) ] averaged (1/540) over ordered pairs i != j of X with class(i)=a, class(j)=b, |T|>=2, T = common neighbours in Y; rows for a<=b in both signs"""
    W=defaultdict(float); re=np.real
    for X,Y,Z in permutations(range(3)):
        c=[five(o.d(i,Y,Z)) for i in range(10*X,10*X+10)]
        for i in range(10*X,10*X+10):
            for j in range(10*X,10*X+10):
                if i==j: continue
                T=[y for y in range(10*Y,10*Y+10) if o.a[i,y] and o.a[j,y]]
                if len(T)<2: continue
                a,b=c[i%10],c[j%10]; xs=np.array([o.G[y,i] for y in T]); ss=np.array([o.G[y,j] for y in T]); z=sum(abs(xs*ss)**2); yy=abs(np.vdot(xs,ss))**2
                for s in (1,-1): W[a,b,s]+=90/540*(9*sum(abs(xs*np.sqrt(o.p[i])+s*ss*np.sqrt(o.p[j]))**2)-2*(z-yy))
    rs=M.rows('I','fastcancel.py:apply:55'); assert len(rs)==28
    for k,row in enumerate(rs):
        a,b,s=int(row.loc['a']),int(row.loc['b']),int(row.loc['k']); R.add('fastcancel:55 '+('a=b' if a==b else 'a<b'),W[a,b,s] if mut!='sym' else (W[a,b,s]+W[b,a,s])/2,M.value(row,x),90,(n,a,b,s))
if __name__=='__main__':
    M=Model(); R=Report(); C=set()
    for n in [int(v) for v in sys.argv[1:]] or [3,1,27,0]: C|=set(run2(n,M,R,n))
    print('classes',len(C)); R.show()
