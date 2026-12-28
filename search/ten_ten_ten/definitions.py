"""Definition of the variables of the model (elem.py), as a program: the value of every averaged variable for a configuration of 30 vectors, given by coefficient vectors over the events
f_1..f_30 and a Hermitian Gram matrix F of these events. Nothing of the model code is used except the names of the variables. The proofs in exclusions/14-ten-ten-ten/ refer to it
(there "evalmodel.py"); the verification programs do not import it. Copy of search/minimality_work/round10/elementary/control/evalmodel.py, where the numerical controls use it."""
import sys,pickle; from itertools import permutations; from collections import defaultdict; import numpy as np
def merge(key,i,j,sym):
    f=lambda k:k if k==0 else 1+((k-1)^1)
    q=tuple(sorted((i,j)))
    return min(q,tuple(sorted((f(i),f(j))))) if sym else q
def wname(d):      # class of a neighbour in wedges.py, mode five
    return 0 if d[0]<=2 else 1 if d[1]<=2 else 2 if d==(3,3) else 3 if d[0]==3 else 4
clip4=lambda x:min(4,x)
def simplify(w):
    out=''
    for c in w:
        if out[-1:]!=c: out+=c
    out=out.strip('a'); return min(out,out[::-1])
class Config:
    def __init__(s,ctx,adj,F):
        s.ctx,s.adj,s.F=[list(c) for c in ctx],np.array(adj,bool),np.array(F,complex); s.p=np.real(np.diag(s.F)).copy(); s.n=n=len(F); s.col=np.zeros(n,int)
        for a,c in enumerate(s.ctx): s.col[c]=a
        s.I=np.eye(n,dtype=complex); s.psi=sum(s.I[c].sum(0) for c in s.ctx)/3      # the state: the same vector for every context if the row sums hold
        s.P=[np.diag(np.isin(np.arange(n),c)/s.p)@s.F for c in s.ctx]          # projections onto the contexts, on coefficient vectors
    def ip(s,x,y): return np.vdot(x,s.F@y)
TOL=1e-9
def evaluate(c,ids,reps):
    """values of all variables; reps: names (c,edges,counts) for which pair variables exist"""
    vals={}; miss=[]; F,p,adj,I=c.F,c.p,c.adj,c.I; T=10*p; deg=lambda i,a:int(adj[i,c.ctx[a]].sum())
    def put(key,v):
        if key not in ids:
            if abs(v)>1e-9: miss.append((key,v))
            return
        k=ids[key]
        if k in vals: assert abs(vals[k]-v)<10*TOL*(1+abs(v)),('two values',key,vals[k],v)
        vals[k]=v
    freq=defaultdict(float); gram={}; pq=defaultdict(lambda:defaultdict(float)); R=defaultdict(lambda:defaultdict(float)); E=defaultdict(lambda:defaultdict(float)); SW=defaultdict(float); PC=defaultdict(lambda:np.zeros(3)); WG=defaultdict(float); words=defaultdict(float); info={}
    Z=abs(F)**2/np.outer(p,p); X=10*np.real(F)
    for perm in permutations(range(3)):
        A,B,C=[c.ctx[a] for a in perm]; PA,PB,PC_=[c.P[a] for a in perm]; pr=(PA,PB,PC_); D3=[A,B,C]
        dg=lambda j,a,b:(deg(j,perm[a]),deg(j,perm[b]))
        for i in A:
            d=dg(i,1,2); n60=1/60; f=I[i]; nb=[I[[y for y in Y if adj[i,y]]].sum(0) if any(adj[i,y] for y in Y) else np.zeros(c.n,complex) for Y in (B,C)]
            Bf,Cf=PB@f,PC_@f; V=[f,nb[0],nb[1],Bf,Cf,PC_@nb[0],PB@nb[1],PC_@Bf,PB@Cf]; AV=[PA@v for v in V]; M=np.array(V); GV=np.real(M.conj()@F@M.T); GA=np.real(np.array(AV).conj()@F@np.array(AV).T); r=R[d]
            for a in range(9):
                for b in range(a,9): r['T',a,b]+=10*GV[a,b]*n60; r['A',a,b]+=GA[a,b]*n60
            NB,NC=[[y for y in Y if adj[i,y]] for Y in (B,C)]; q=[sum(Z[i,y] for y in Y) for Y in (NB,NC)]; m=[sum(T[y] for y in Y) for Y in (NB,NC)]
            for k,v in dict(r=1,H=T[i]**2,diag=q[0]**2,mix=q[0]*q[1],mass2=m[0]**2,massm=m[0]*m[1],qm1=m[0]*q[0],qm0=m[1]*q[0]).items(): r[k]+=v*n60
            g=f/np.sqrt(p[i]); u,v=PB@g,PC_@g; z,w=PC_@u,PB@v; U,VV=u-PA@u,v-PA@v
            r['C']+=np.real(c.ip(z,z))*n60; r['X']+=np.real(c.ip(z,w))*n60; r['uz']+=np.real(c.ip(PA@u,z))*n60; r['uw']+=np.real(c.ip(PA@u,w))*n60
            Q=dict(a=PA,b=PB,c=PC_)
            for key in WORDS.get(d,()):
                y=g
                for ch in key[::-1]: y=Q[ch]@y
                words[d,key]+=np.real(c.ip(g,y))*n60
            U4=[U,VV,z]
            for j in B:                                    # columns on the nonneighbours in B
                if adj[i,j]: continue
                cc=[None,None]+[c.ip(I[j],x)/np.sqrt(p[j]) for x in U4]
                for a in range(2,5):
                    for b in range(a,5): r['N',a,b]+=np.real(np.conj(cc[a])*cc[b])*n60
            za,zb=defaultdict(float),defaultdict(float)
            for y in NB: za[wname(dg(y,0,2))]+=Z[i,y]
            for y in NC: zb[wname(dg(y,0,1))]+=Z[i,y]
            for a in za:
                for b in za:
                    if a<=b: WG['intra',d,a,b]+=za[a]*za[b]*n60
                for b in zb: WG['inter',d,a,b]+=za[a]*zb[b]*n60
            for dest in (0,1):
                for j in D3[dest]:
                    if i==j: continue
                    N=1/(6*10*(9 if dest==0 else 10)); e=dg(j,1,2) if dest==0 else dg(j,0,2); edge=bool(adj[i,j])
                    cells={}; cnt=[]
                    for a,Y in enumerate(D3):
                        t=[[],[],[]]
                        for y in Y:
                            if y in (i,j): continue
                            k=int(adj[i,y])+2*int(adj[j,y])
                            if k: t[k-1].append(y)
                        cnt.append(tuple(map(len,t))); cells.update({(a,k+1):t[k] for k in range(3) if t[k]})
                    cnt=tuple(cnt); key=((0,dest),((0,1),) if edge else (),cnt); freq[key]+=N; info[key]=(d,e)
                    if key in reps:
                        L=[c.psi,I[i],I[j]]; lab=sorted(cells); sums=[I[cells[x]].sum(0) for x in lab]; L+=sums; pn=[]
                        for h,(a,t) in enumerate(lab,3):
                            if a in (0,dest): continue
                            for s in (0,1):
                                if t>>s&1:
                                    o=np.zeros(c.n,complex); fr=F[:,(i,j)[s]]
                                    for y in cells[a,t]: o[y]=fr[y]/p[y]
                                    pn.append((s,a,t,h,len(L))); L.append(o)
                        L=np.array(L); G=10*np.real(L.conj()@F@L.T); gram.setdefault(key,[np.zeros_like(G),lab,pn])[0].__iadd__(G*N)
                    if edge:
                        ee=E[d,e]; zz=Z[i,j]; r1=10*F[j,i]/np.sqrt(p[i]*p[j]); cc=[r1,np.sqrt(T[i]*T[j])]+[10*c.ip(I[j],x)/np.sqrt(p[j]) for x in U4]
                        for k,v in dict(square=zz,half=T[i]*T[j]/2,edge4=zz*zz,edge2=T[i]**2/2,marked=T[i]*T[j]*zz/2).items(): ee[k]+=v*N
                        for a in range(5):
                            for b in range(a,5): ee['c',a,b]+=np.real(np.conj(cc[a])*cc[b])/10*N
                        pq[key]['energy']+=T[i]*zz*N
                    else:
                        P_=pr[1:] if dest==0 else pr[2:]; be=[c.ip(I[j],Px@I[i])/np.sqrt(p[i]*p[j]) for Px in P_]; o=pq[key]; o['prod']+=T[i]*T[j]/2*N
                        for a,x in enumerate(be): o['n',a]+=abs(x)**2*N
                        if dest==0:
                            o['mix']+=np.real(np.conj(be[0])*be[1])*N; h=np.real(c.ip(PB@I[i],PC_@I[j]))+np.real(c.ip(PC_@I[i],PB@I[j])); hc=c.ip(I[j],PB@(PC_@I[i]))+c.ip(I[j],PC_@(PB@I[i])); eps=4*hc/np.sqrt(p[i]*p[j])-9*np.sqrt(p[i]*p[j]); o['pn']+=abs(eps)**2*N
                            for a in (0,1): o['pm',a]+=np.real(np.conj(be[a])*eps)*N
                        else:
                            K=[y for y in C if adj[i,y] and adj[j,y]]
                            if K:
                                k=(tuple(sorted((tuple(map(clip4,d)),tuple(map(clip4,e))))),len(K)); t=PC[k]
                                for y in K: a=X[i,y]+X[j,y]; t+=np.array([10*T[i]*0+100*abs(F[i,y])**2+100*abs(F[j,y])**2+2*X[i,y]*X[j,y],a*T[y],T[y]**2])*N*10/100
                    # swapped.py, mode medium
                    o=tuple(min(4,max(3,x)) for x in d); k=((e if dest==0 else (0,e[1])),tuple(x[2] for x in cnt[1+dest:]),o); x1=c.ip(I[j],nb[dest])/np.sqrt(p[j])
                    if k[1][0]: SW[dest,k,'norm']+=abs(x1)**2*N
                    if dest==0 and k[1][0] and k[1][1]: SW[0,k,'mix']+=np.real(np.conj(x1)*c.ip(I[j],nb[1])/np.sqrt(p[j]))*N
    # pair types
    for key,v in freq.items():
        if key in reps: put((key,'r'),v)
    for key,(G,lab,pn) in gram.items():
        put((key,0),G[1,1]); put((key,1),G[2,2]); n=3+len(lab)
        if key[1]: put((key,'x'),G[1,2])
        else: assert abs(G[1,2])<1e-9
        for a in range(3,n):
            put((key,a,a),G[a,a]); assert abs(G[a,a]-G[a,0])<TOL
            for s in (0,1):
                if lab[a-3][1]>>s&1: put((key,a,s+1),G[a,s+1])
                else: assert abs(G[a,s+1])<1e-9
            for b in range(3,a): put((key,a,b),G[a,b])
        for s,a,t,h,v in pn:
            put((key,'norm',s,h),G[v,v])
            for s2,a2,t2,h2,v2 in pn:
                if v2<v and (a2,t2)==(a,t): put((key,'cross',a),G[v,v2])
                elif v2<v: put((key,'entry',v,v2),G[v,v2])
            for b in range(3,n):
                if b!=h: put((key,'entry',v,b),G[v,b])
    for key,o in pq.items():
        dest=key[0][1]; d,e=info[key]
        if key[1]: put(('energy',key[2]),o['energy']); continue
        a=tuple(z[2] for z in key[2][1+dest:]); label=(tuple(sorted((d,e))),a); flip=False
        if dest==0: ex=(tuple(sorted((d[::-1],e[::-1]))),a[::-1]); flip=ex<label; label=min(label,ex)
        k=(dest,label); put(('four','product',k),o['prod']); n=a[0]; m=0 if dest else a[1]; sd=dest==0 and n==m and tuple(sorted((d[::-1],e[::-1])))==label[0]; i1,i2=int(flip),int(not flip and not sd)
        if n: put(('four','norm',k,i1),o['n',0])
        else: assert o['n',0]<1e-9
        if dest==0:
            if m: put(('four','norm',k,i2),o['n',1])
            if n and m: put(('four','mix',k),o['mix'])
            if n: put(('four','path_mix',k,i1),o['pm',0])
            if m: put(('four','path_mix',k,i2),o['pm',1])
            put(('four','path_norm',k),o['pn'])
    for (d,e),o in E.items():
        put(('four','edge2',d,e),o['edge2'])
        if d>e: continue
        for k,v in dict(square=('d19','square'),half=('d19','half_product'),edge4=('four','edge4'),marked=('four','marked_energy')).items(): put(v+((d,e),),o[k])
        done={}
        for a in range(5):
            for b in range(max(2,a),5):
                fa,fb=[(0,1,2,4,3)[x] for x in (a,b)]; key=('four','edge_comm',d,e,a,b)
                if d==e and key not in ids: continue
                put(key,o['c',a,b])
    tot=defaultdict(float)
    for d,r in R.items():
        e=d[::-1]; md=min(d,e); s=d==e
        for a in range(1,5):
            for b in range(a,5):
                if (a-b)%2==0 and not a==b==1 and not a==b==2 and d<=e: put(('twice',d,merge(None,a,b,s)),r['T',a+4,b+4]) if merge(None,a,b,s)==(a,b) else None
                if (a-b)%2==0 and d<=e: assert abs(r['T',a+4,b+4]-r['T',min(a,b+4),max(a,b+4)])<TOL*10
        for a in (5,7):
            for b in (6,8):
                if d<=e and merge(None,a,b,s)==tuple(sorted((a,b))): put(('twice',d,tuple(sorted((a,b)))),r['T',min(a,b),max(a,b)])
        if d<=e:
            for a in range(9):
                for b in range(a,9):
                    if ('four','incA',d,a,b) in ids: put(('four','incA',d,a,b),r['A',a,b])
        put(('d19','half_second',md),r['H']/2); put(('four','diag',d),r['diag']); put(('four','diag_mix',md),r['mix']); put(('four','mass2',d),r['mass2']/64); put(('four','mass_mix',md),r['massm']/64); put(('four','qm',d,1),r['qm1']/8); put(('four','qm',d,0),r['qm0']/8)
        put(('four','C',d),r['C']); put(('four','X',md),r['X']); put(('four','comm_uz',d),r['uz']); put(('four','comm_uw',d),r['uw'])
        for a in range(2,5):
            for b in range(a,5): put(('four','nonedge_comm',d,a,b),r['N',a,b])
        tot['C']+=60*r['C']; tot['X']+=60*r['X']
    trF=lambda n:sum(np.real(np.trace(x)) for x in ()) 
    S=sum(c.P); W2=np.trace(S@S); W4=np.trace(S@S@S@S)
    Qv=60*sum(o['square'] for o in E.values())*10; put(('four','sum','Q'),Qv/32); Kv=sum(np.real(np.trace(c.P[a]@c.P[b]@c.P[a]@c.P[b])) for a in range(3) for b in range(3) if a!=b); put(('four','sum','D'),(Kv-Qv/2+3/8)/32); put(('four','sum','C'),tot['C']/32); put(('four','fifth'),tot['X']/64)
    for (d,u),v in words.items(): put(('four','word',d,u),v)
    for (k,d,a,b),v in WG.items():
        if k=='intra': put(('four',k,d,a,b),v)
        else: put(('four',k)+min((d,a,b),(d[::-1],b,a)),v)
    for (dest,k,kind),v in SW.items():
        if kind=='mix': k=min(k,(k[0][::-1],k[1][::-1],k[2][::-1]))
        put(('four','swap',dest,k,kind),v)
    for k,t in PC.items():
        for a in range(3): put(('four','pathcov',1,k,a),t[a])
    # moments up to order four
    mk=defaultdict(dict)
    for key,idx in ids.items():
        if key and isinstance(key,tuple) and key[0]=='moment': mk[key[1]].setdefault(key[2],{})[key[3]]=idx
    for cc,table in mk.items() if c.n==30 else ():
        n=len(cc); acc=defaultdict(float); cntt=0
        import itertools
        for perm in permutations(range(3)):
            for x in itertools.product(*(c.ctx[perm[a]] for a in cc)):
                if len(set(x))<n: continue
                cntt+=1; ed=tuple((a,b) for a in range(n) for b in range(a+1,n) if adj[x[a],x[b]])
                t=table.get(ed)
                if t:
                    for mark,idx in t.items(): acc[idx]+=1 if not mark else T[x[mark[0]]] if len(mark)==1 else X[x[mark[0]],x[mark[1]]]
        for t in table.values():
            for idx in t.values(): vals[idx]=acc[idx]/cntt
    return vals,freq,miss
WORDS=defaultdict(list)
def setup(ids):
    for k in ids:
        if isinstance(k,tuple) and k[:2]==('four','word'): WORDS[k[2]].append(k[3])
