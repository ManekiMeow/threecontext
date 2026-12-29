"""Second, independent assembly of all rows of incidence.py and incidence_projection.py, compared with the stored rows on EVERY pair type of the model, also those that never occurred in a graph.

Every canonical pair type gets its own random local configuration: events i, j, the events of the cells (neighbours of i or j) with random complex overlaps of the allowed zero pattern, and a random
frequency. The four (two) equivalent ordered types get the same data with exchanged roles, as in evalmodel.py. The pair variables are computed from these data by the definitions of evalmodel.py.
Quantities of a single event (names 'twice', 'incA', 'C', 'X', 'comm_*', 'nonedge_comm', 'diag', 'mass', 'qm', 'word', 'half_second') get independent random values with the symmetry of the exchange of B and C.
The rows are linear in all these numbers. So equality for random numbers shows that every coefficient of every pair type is the one of the formulas of REPORT.md, written here again from the formulas.
usage: shapes.py SEED"""
import os,sys; os.chdir(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.dont_write_bytecode=True
from bench import *; import time
from collections import defaultdict
from witness import CLASSES,capn
rev=lambda d:d[::-1]; md=lambda d:min(d,d[::-1])
def deg(key,i):
    c,e,n=key; return tuple(n[a][i]+n[a][2]+int(bool(e) and c[1-i]==a) for a in range(3) if a!=c[i])
def image(key,flip,ex):
    c,e,n=key; b=(0,2,1) if ex else (1,0,2) if flip and c[1] else (0,1,2); return (c,e,tuple(tuple(n[b[a]][(3-t if flip and t!=3 else t)-1] for t in (1,2,3)) for a in range(3)))
class Local:
    """random local configuration of a pair type; events 0=i, 1=j, then the cells; the last basis vector is psi"""
    def __init__(s,key,rng):
        s.key=key; c,e,n=key; s.cells={}; k=2
        for a in range(3):
            for t in (1,2,3):
                if n[a][t-1]: s.cells[a,t]=list(range(k,k+n[a][t-1])); k+=n[a][t-1]
        s.p=p=rng.uniform(.02,.11,k); H=np.zeros((k+1,k+1),complex); H[:k,:k]=np.diag(p); r=lambda:.03*(rng.normal()+1j*rng.normal())
        def put(x,y,v): H[x,y]=v; H[y,x]=np.conj(v)
        if e: put(0,1,r())
        L=sorted(s.cells.items())
        for (a,t),Y in L:
            for y in Y:
                if t&1: put(0,y,r())
                if t&2: put(1,y,r())
            for (b,u),Z in L:
                if a<b and not t&u:
                    for y in Y:
                        for z in Z: put(y,z,r())
        H[k,k]=1; H[k,:k]=p; H[:k,k]=p; s.H=H; s.k=k; s.w=rng.uniform(.5,1.5); s.edge=np.array([r() for _ in range(3)])*10    # coefficients of U, V, z at j, for an edge
    def view(s,flip,ex):
        """the same data with the roles of i, j exchanged and/or two contexts renamed: i, j, cells by new names"""
        c=s.key[0]; a_new={0:0,1:2,2:1} if ex else {0:1,1:0,2:2} if flip and c[1] else {0:0,1:1,2:2}; cells={(a_new[a],3-t if flip and t!=3 else t):Y for (a,t),Y in s.cells.items()}; return (1,0) if flip else (0,1),cells
class Values:
    def __init__(s,M,seed):
        s.M=M; rng=np.random.default_rng(seed); ids=M.ids; x=s.x=np.zeros(max(ids.values())+1); x[0]=1; s.miss=[]; seen={}
        def put(k,v):
            if k not in ids:
                if abs(v)>1e-12: s.miss.append((k,v))
                return
            i=ids[k]; assert i not in seen or abs(seen[i]-v)<1e-10,(k,seen[i],v); seen[i]=v; x[i]=v
        s.col=defaultdict(lambda:np.zeros(10)); s.T0=defaultdict(lambda:np.zeros((5,5))); s.G=defaultdict(lambda:np.zeros((5,5))); s.h=defaultdict(float); s.q=defaultdict(float); s.w=defaultdict(float); s.dd=defaultdict(float); s.K=defaultdict(float); s.U=defaultdict(float)
        s.r=defaultdict(float); s.t=defaultdict(float); s.sum=Counter(); ed=defaultdict(lambda:np.zeros((5,5))); en=defaultdict(float); half=defaultdict(float); sq=defaultdict(float); types=Counter()
        for key in M.reps:
            c,e,n=key; dest=c[1]; L=Local(key,rng); H,p=L.H,L.p; psi=np.zeros(L.k+1,complex); psi[-1]=1; I=np.eye(L.k+1,dtype=complex); ip=lambda a,b:np.vdot(a,H@b); gram=None; fr=0.
            for flip in (0,1):
                for ex in ((0,1) if dest==0 else (0,)):
                    q=image(key,flip,ex); (i,j),cells=L.view(flip,ex); assert tuple(tuple(len(cells.get((a,t),())) for t in (1,2,3)) for a in range(3))==q[2]; N=L.w/(540 if dest==0 else 600); d,f=deg(q,0),deg(q,1); types[q]+=1
                    def P(a,v): out=np.zeros(L.k+1,complex); Y=[y for (b,t),Z in cells.items() if b==a for y in Z]+[y for y,b in ((i,c[0]),(j,c[1])) if b==a]; out[Y]=(H@v)[Y]/p[Y]; return out
                    fi,fj=I[i],I[j]; pi,pj=p[i],p[j]
                    # variables of the pair, by the definition in evalmodel.py
                    if q in M.reps:
                        lab=sorted(cells); V=[psi,fi,fj]+[I[cells[x_]].sum(0) for x_ in lab]; pn=[]
                        for h,(a,t) in enumerate(lab,3):
                            if a in (0,dest): continue
                            for m in (0,1):
                                if t>>m&1: v=np.zeros(L.k+1,complex); Y=cells[a,t]; v[Y]=H[Y,(i,j)[m]]/p[Y]; pn.append((m,a,t,h,len(V))); V.append(v)
                        V=np.array(V); g=10*np.real(V.conj()@H@V.T)*N; gram=g if gram is None else gram+g; fr+=N; info=lab,pn
                    if dest==0:
                        nB,nC=[I[[y for (b,t),Y in cells.items() if b==a and t&1 for y in Y]].sum(0) if any(b==a and t&1 for b,t in cells) else np.zeros(L.k+1,complex) for a in (1,2)]; mB,mC=q[2][1][2],q[2][2][2]
                        Bi,Ci,Bj,Cj=P(1,fi),P(2,fi),P(1,fj),P(2,fj); W=np.array([fi,nB,nC,Bi,Ci]); s.T0[d]+=10*N*np.real(W.conj()@H@W.T); s.r[d]+=N; s.t[d]+=10*pi*N; k=(min(2,mB),min(2,mC),f)
                        s.col[d,k]+=9*10*N*np.array([0,ip(nB,fj).real,ip(nC,fj).real,ip(Bi,fj).real,ip(Ci,fj).real,ip(nB,Cj).real,ip(nC,Bj).real,ip(Bi,Cj).real,ip(Ci,Bj).real,pj])
                        s.sum['B']+=9*mB*10*ip(fj,Bi).real*N; s.sum['C']+=9*mB*10*ip(fj,Ci).real*N; s.sum['S']+=9*mB*100*N*(4*(ip(Bi,Cj)+ip(Ci,Bj)).real-9*pi*pj)
                        be=[ip(fj,Bi)/np.sqrt(pi*pj),ip(fj,Ci)/np.sqrt(pi*pj)]; s.K[d]+=9*N*abs(be[0])**2; s.U[d]+=9*N*np.real(np.conj(be[0])*be[1])
                    elif not e:
                        m=q[2][2][2]; Ci=P(2,fi); s.sum['a']+=10*m*10*N*ip(fj,Ci).real; s.sum['b']+=m*100*pi*pj*N; s.sum['c']+=m*m*100*pi*pj*N
                    else:
                        sgn=(np.conj(L.edge[0]),-np.conj(L.edge[2]),-np.conj(L.edge[1])) if flip else tuple(L.edge); Y=H[j,i]/np.sqrt(pi*pj); cc=np.array([Y,np.sqrt(pi*pj),*sgn]); g=100*N*np.real(np.outer(cc.conj(),cc)); s.G[d]+=g; ed[d,f]+=g; Z=abs(Y)**2
                        s.q[d]+=10*Z*N; s.w[d]+=100*pi*Z*N; s.dd[d]+=100*N*(1-9*pi)*(1-9*pj); en[q[2]]+=10*pi*Z*N; half[d,f]+=50*pi*pj*N; sq[d,f]+=Z*N
                        nB=I[[j]+[y for (b,t),W in cells.items() if b==1 and t&1 for y in W]].sum(0); s.h[d]+=100*N*ip(nB,P(2,fj)).real
            put((key,'r'),fr); lab,pn=info; n_=3+len(lab); put((key,0),gram[1,1]); put((key,1),gram[2,2])
            if e: put((key,'x'),gram[1,2])
            for a in range(3,n_):
                put((key,a,a),gram[a,a])
                for m in (0,1):
                    if lab[a-3][1]>>m&1: put((key,a,m+1),gram[a,m+1])
                for b in range(3,a): put((key,a,b),gram[a,b])
            for m,a,t,h,v in pn:
                put((key,'norm',m,h),gram[v,v])
                for m2,a2,t2,h2,v2 in pn:
                    if v2<v: put((key,'cross',a) if (a2,t2)==(a,t) else (key,'entry',v,v2),gram[v,v2])
                for b in range(3,n_):
                    if b!=h: put((key,'entry',v,b),gram[v,b])
            # variables of labels: the images with the same ordered type are added, different ordered types must give the same number
            s._labels(put,key,L,H,p)
        for (d,f),g in ed.items():
            if d<=f:
                for a in range(5):
                    for b in range(max(2,a),5):
                        if d<f or ('four','edge_comm',d,f,a,b) in ids: put(('four','edge_comm',d,f,a,b),g[a,b]/10)
                put(('d19','square',(d,f)),sq[d,f]); put(('d19','half_product',(d,f)),half[d,f])
        for k,v in en.items(): put(('energy',k),v)
        s.types=types
        # quantities of single events
        z=lambda *k:rng.normal(size=k); R=s.R={}; S9=[0,2,1,4,3,6,5,8,7]
        for d in CLASSES:
            if d>rev(d): continue
            e=rev(d); same=d==e
            for nm,sh in (('T',9),('A',9)):
                a=z(sh,sh); a=a+a.T; b=a[np.ix_(S9,S9)]
                if same: a=b=(a+b)/2
                R[nm,d],R[nm,e]=a,b
            for nm in ('C','uz','uw','diag','mass2','qm1','qm0'): a,b=z(),z(); R[nm,d],R[nm,e]=(a,a) if same else (a,b)
            for nm in ('X','p2','diagmix','mixm'): R[nm,d]=R[nm,e]=z()
            for q in {d,e}: a=z(3,3); R['n',q]=a+a.T
        for k in ids:
            if k[0]=='twice': _,d,(a,b)=k; a,b=(a+4,b+4) if a<5 else (a,b); put(k,10*R['T',d][a,b])
            if k[:2]==('four','incA'): put(k,R['A',k[2]][k[3],k[4]])
            if k[:2]==('four','C'): put(k,R['C',k[2]])
            if k[:2]==('four','X'): put(k,R['X',k[2]])
            if k[:2]==('four','comm_uz'): put(k,R['uz',k[2]])
            if k[:2]==('four','comm_uw'): put(k,R['uw',k[2]])
            if k[:2]==('four','nonedge_comm'): put(k,R['n',k[2]][k[3]-2,k[4]-2])
            if k[:2]==('four','diag'): put(k,R['diag',k[2]])
            if k[:2]==('four','diag_mix'): put(k,R['diagmix',k[2]])
            if k[:2]==('four','mass2'): put(k,100*R['mass2',k[2]]/64)
            if k[:2]==('four','mass_mix'): put(k,100*R['mixm',k[2]]/64)
            if k[:2]==('four','qm'): put(k,10*R['qm%d'%k[3],k[2]]/8)
            if k[:2]==('d19','half_second'): put(k,100*R['p2',k[2]]/2)
            if k[:2]==('four','word'): R.setdefault(('word',k[2],k[3]),z()); put(k,R['word',k[2],k[3]])
        s.assigned=set(seen)
    def _labels(s,put,key,L,H,p):
        """variables named by the label of a nonadjacent pair: sums over the ordered pairs of one ordered type"""
        c,e,n=key; dest=c[1]
        if e: return
        acc=defaultdict(lambda:defaultdict(float))
        for flip in (0,1):
            for ex in ((0,1) if dest==0 else (0,)):
                q=image(key,flip,ex); (i,j),cells=L.view(flip,ex); N=L.w/(540 if dest==0 else 600); o=acc[q]; o['prod']+=50*p[i]*p[j]*N
                if dest==0:
                    be=[sum(H[j,y]*H[y,i]/p[y] for y in cells.get((a,3),()))/np.sqrt(p[i]*p[j]) for a in (1,2)]; o['n0']+=abs(be[0])**2*N; o['n1']+=abs(be[1])**2*N; o['mix']+=np.real(np.conj(be[0])*be[1])*N
        for q,o in acc.items():
            d,f=deg(q,0),deg(q,1); a=tuple(z[2] for z in q[2][1+dest:]); label=(tuple(sorted((d,f))),a); flip=False
            if dest==0: ex=(tuple(sorted((rev(d),rev(f)))),rev(a)); flip=ex<label; label=min(label,ex)
            k=(dest,label); put(('four','product',k),o['prod'])
            if dest: continue
            sd=a[0]==a[1] and tuple(sorted((rev(d),rev(f))))==label[0]
            if a[0]: put(('four','norm',k,int(flip)),o['n0'])
            if a[1]: put(('four','norm',k,int(not flip and not sd)),o['n1'])
            if a[0] and a[1]: put(('four','mix',k),o['mix'])
def expected(v,cols):
    """all rows from the formulas; T and A scaled by 10, P by 100"""
    R=v.R; out={}; T,A,P,G,N={},{},{},{},{}
    for d in CLASSES: G[d]=v.G[d]
    Z=np.zeros
    for d in CLASSES:
        e=rev(d); t=Z((9,9)); t[:5,:5]=v.T0[d]; r=10*R['T',d]
        for a,b,x in ((5,5,v.h[d]),(7,7,r[7,7]),(5,7,r[5,7]),(6,6,v.h[e]),(8,8,r[8,8]),(6,8,r[6,8]),(5,6,r[5,6]),(5,8,r[5,8]),(6,7,r[6,7]),(7,8,r[7,8])): t[a,b]=t[b,a]=x
        for a,b in ((1,5),(3,7),(2,6),(4,8)): t[a,b]=t[b,a]=t[b,b]                         # <n_B|C n_B>=||C n_B||^2 and so on
        for a,b in ((1,7),(3,5),(2,8),(4,6)): t[a,b]=t[b,a]=t[(a+4 if a<5 else a),(b+4 if b<5 else b)]
        T[d]=t; a=10*R['A',d].copy(); a[0]=t[0]; a[:,0]=t[:,0]
        for i,k,g in ((1,3,G[d][1,2]),(1,4,G[d][1,3]),(2,4,G[e][1,2]),(2,3,G[e][1,3])): a[i,k]=a[k,i]=t[i,k]-g
        A[d]=a; m=[0,1,2,0,0,1,2,0,0]; c={(0,0):100*R['p2',d],(0,1):10*G[d][1,1],(0,2):10*G[e][1,1],(1,1):100*R['mass2',d],(2,2):100*R['mass2',e],(1,2):100*R['mixm',d]}
        P[d]=np.array([[c[tuple(sorted((x,y)))] for y in m] for x in m]); g=G[d]; V1=10*R['C',e]; p=v.t[d]; n=Z((5,5)); n[0]=[V1,p,-10*R['uw',d],V1-10*R['uz',e],10*R['X',d]]; n[1,1:]=[p-g[1,1],-g[1,2],-g[1,3],p-g[1,4]]; n[2:,2:]=10*R['n',d]; n=np.triu(n)+np.triu(n,1).T; N[d]=n
    q=v.q; K={d:v.K[d]+R['diag',d] for d in CLASSES}; U={d:v.U[d]+R['diagmix',d] for d in CLASSES}; w,r,t=v.w,v.r,v.t; SW={}
    for d in CLASSES:
        i=[1,2,3,4]; j=[5,6,7,8]; f=lambda M,x,y:M[d][np.ix_(x,y)]; SW[d]=10*(f(T,i,i)+4*f(T,j,j)-2*(f(T,j,i)+f(T,i,j))+4*(f(A,j,i)+f(A,i,j)))-9*f(P,i,i)
    B=v.sum['B']+sum(d[0]*w[d] for d in CLASSES); C=v.sum['C']+sum(d[0]*w[rev(d)] for d in CLASSES); a,b,c=v.sum['a'],v.sum['b'],v.sum['c']; D=sum(d[0]*t[d] for d in CLASSES); e=sum(10*R['T',d][5,6] for d in CLASSES); NN=sum(N.values()); lin=np.array([4,-9,-4,-4,4])
    out['E55']={d:G[d][1,4]-T[d][5,7] for d in CLASSES}; out['I58']={d:10*r[d]-9*t[d]-v.dd[d]-lin@N[d]@lin for d in CLASSES}
    J=np.zeros((5,4)); J[0,0]=J[1,1]=J[2,2]=J[3,3]=J[4,3]=1; g=J.T@NN@J; l=np.array([a,b,-e,a]); out['G64']=np.block([[g,l[:,None]],[l[None],np.array([[c]])]])
    for z in (1,-1): x=3*sum(G[d][1,2]+z*G[d][1,3] for d in CLASSES); out['G72',z]=np.array([[D-B-z*a,x],[x,10*sum(q[d]-K[d]-z*U[d] for d in CLASSES)]])
    p2=sum(100*R['p2',d] for d in CLASSES); x=40*sum(G[d][1,2]+G[d][1,3] for d in CLASSES); h=40*sum(w[d] for d in CLASSES)-10-3*p2; out['G79']=np.array([[20*(D-B-a),0,x],[0,10-p2,h],[x,h,10-9*p2]])
    tot=lambda X,i,j:sum(X[d][i,j] for d in CLASSES); out['E48']=[tot(A,3,5)-tot(A,1,8),tot(A,3,6)-tot(T,6,7)]
    out['E49']=[tot(A,1,1)-B,tot(A,1,2)-a,tot(T,1,5)-C,sum(SW[d][0,0] for d in CLASSES)-v.sum['S']-sum(d[0]*(10*t[d]-9*100*R['p2',d]) for d in CLASSES)]
    al=sum(SW[d][0,1] for d in CLASSES)-40*e+90*b; l=np.array([80*a,80*b,-80*e,80*a-al,al]); out['G54']=np.block([[80*NN,l[:,None]],[l[None],np.array([[80*c]])]])
    W=['','b','c','cb','bc']; I5=[0,3,4,7,8]
    def word(d,u):
        x=''
        for ch in u:
            if x[-1:]!=ch: x+=ch
        x=x.strip('a'); x=min(x,x[::-1]); y=x.translate(str.maketrans('bc','cb')); y=min(y,y[::-1]); e=rev(d)
        if x=='': return r[d]                                                             # frequency of the class, from the pairs in one context
        for z,f in ((x,d),(y,e)):
            if z=='b': return q[f]
            if z=='bab': return K[f]
            if z=='bcb': return R['C',f]
        if 'bc'==x: return 0.
        if x=='bac': return U[d]
        if x=='bcbc': return R['X',d]
        for z,f in ((x,d),(y,e)):
            if ('word',f,z) in R: return R['word',f,z]
        raise KeyError((d,u))
    for d in CLASSES:
        n0=[d[0],d[1]]
        if d<=rev(d):
            k=cols[d]; n=9+len(k); g=Z((n,n)); g[:9,:9]=A[d]
            for c_,x in enumerate(k,9): y=v.col[d,x]; g[:9,c_]=g[c_,:9]=y[:9]; g[c_,c_]=y[9]
            out['102',d]=g; out['103',d]=10*A[d]-P[d]; out['104',d]=(T[d]-A[d])[1:,1:]; aa,bb=capn(d); u=lambda x,y:x[::-1]+'a'+y
            wa=np.array([[word(d,u(x,y)) for y in W] for x in W]); wn=np.array([[word(d,x[::-1]+y) for y in W] for x in W]); out['145',d,False]=aa*(10*wa-t[d])-bb*(10*A[d]-P[d])[np.ix_(I5,I5)]; out['145',d,True]=(aa*(wn-wa)-bb*(T[d]-A[d])[np.ix_(I5,I5)])[1:,1:]
            for i in (1,2):
                if i==2 and d==rev(d): continue
                Y=[i,i+2]; y=[i-1,i+1]; Ti,Pi,Si=T[d][np.ix_(Y,Y)],P[d][np.ix_(Y,Y)],SW[d][np.ix_(y,y)]; m=d[i-1]; f=d if i==1 else rev(d); out['124',d,i]=10*Ti-Pi-Si; X=bb*(10*m*Ti-9*Pi-Si); X[1,1]=aa*(10*m*q[f]-90*R['qm1',f])-bb*Si[1,1]; out['130',d,i]=X; out['131',d,i]=100*(1-m)*r[f]+10*(8+m)*Ti[0,0]-9*Pi[0,0]-Si[0,0]
    return out
if __name__=='__main__':
    t=time.time(); seed=int(sys.argv[1]) if len(sys.argv)>1 else 1; M=Model(); v=Values(M,seed); cols=pickle.load(open('columns.pkl','rb')); E=expected(v,cols); x=v.x; print('ordered pair types',len(v.types),'variables assigned',len(v.assigned),'missing names',len(v.miss),v.miss[:3])
    I='incidence.py:apply:'; J='incidence_projection.py:'; b=J+'build_degree:'; jobs=[]; order=[r.loc['h'] for r in M.rows('I',I+'58')]
    for r,h in zip(M.rows('E',I+'55'),order): jobs.append((r,E['E55'][h]))
    for r,h in zip(M.rows('I',I+'58'),order): jobs.append((r,E['I58'][h]))
    r,=M.rows('G',I+'64'); jobs.append((r,E['G64'])); jobs+=[(r,E['G72',r.loc['z']]) for r in M.rows('G',I+'72')]; r,=M.rows('G',I+'79'); jobs.append((r,E['G79']))
    jobs+=list(zip(M.rows('E',J+'apply:48'),E['E48']))+list(zip(M.rows('E',J+'apply:49'),E['E49'])); r,=M.rows('G',J+'apply:54'); jobs.append((r,E['G54']))
    for l in ('102','103','104'): jobs+=[(r,E[l,r.loc['h']]) for r in M.rows('G',b+l)]
    for l,k in (('124','G'),('130','G'),('131','I')): jobs+=[(r,E[l,r.loc['h'],r.loc['i']]) for r in M.rows(k,b+l)]
    jobs+=[(r,E['145',r.loc['h'],r.loc['comp']]) for r in M.rows('G',b+'145')]; err=Counter(); dev=Counter(); big=Counter(); num=Counter(); ent=Counter(); use=set(); bad=[]
    for r,w in jobs:
        m=np.asarray(M.value(r,x)); w=np.asarray(w,float); e=abs(m-w).max(); sc=M.scale(r,x); k=r.kind,r.line; err[k]=max(err[k],e/(1+sc)); dev[k]=max(dev[k],e); big[k]=max(big[k],abs(m).max()); num[k]+=1
        for f in ([e_ for q in r.form for e_ in q] if r.kind=='G' else [r.form]): use|=set(f); ent[k]+=bool(f)
        if e>1e-9*(1+sc): bad.append((k,r.loc.get('h'),e,sc))
    for k in sorted(num): print('%-46s rows %3d nonzero forms %6d  largest value %9.3g  largest deviation %.1e (relative %.1e)'%(' '.join(k),num[k],ent[k],big[k],dev[k],err[k]))
    print('smallest absolute value of a variable in these rows %.1e'%min(abs(x[i]) for i in use)); print('variables in these rows',len(use),'without a value',len(use-v.assigned-{0}),[M.inv.get(i) for i in list(use-v.assigned-{0})[:5]]); print('deviating rows',len(bad),bad[:12],'%.0fs'%(time.time()-t))
