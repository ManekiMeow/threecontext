"""Rows of model.py:profile and projections.py compared with averages of numbers and Gram matrices written down for ONE ordered triple (order, i, j) or ONE root.
Equations are tested side by side where the two sides use different variables (through_cell with two events of X), otherwise by their value."""
from t_types import *
def cells(o,i,j,X,Y,Z):
    """cells in the order context 0,1,2 (here X,Y,Z), mask 1,2,3"""
    out=[]
    for a,c in enumerate((X,Y,Z)):
        for m in (1,2,3):
            S=[y for y in range(10*c,10*c+10) if y not in (i,j) and int(o.a[i,y])+2*int(o.a[j,y])==m]
            if S: out.append((a,m,S))
    return out
def run3(n,M,R,seed=0,cfg=None):
    cfg=cfg or cfg_of(COV[n],seed); x=M.x(cfg); o=O(cfg); t,p,re=o.t,o.p,np.real; s_=lambda S:sum((o.f[y] for y in S),np.zeros(30,complex)); acc={}
    proj=lambda S,v:sum((o.f[y]*(o.ip(o.f[y],v)/p[y]) for y in S),np.zeros(30,complex))
    top=defaultdict(lambda:np.zeros((6,6))); col=defaultdict(lambda:defaultdict(lambda:np.zeros(7))); two=defaultdict(lambda:np.zeros(7)); Tc=defaultdict(lambda:np.zeros(7)); Ts=defaultdict(lambda:np.zeros(7)); wt={}
    for kind,ty,i,j,X,Y,Z in triples(o):
        w=1/540 if kind==0 else 1/600; ce=cells(o,i,j,X,Y,Z); L=[o.psi,o.f[i],o.f[j]]+[s_(S) for _,_,S in ce]
        for a,m,S in ce:
            if a in ((0,) if kind==0 else (0,1)): continue
            L+=[proj(S,o.f[(i,j)[b]]) for b in (0,1) if m>>b&1]
        L=np.array(L); g=10*re(L.conj()@o.F@L.T); A=acc.setdefault(ty,dict(r=0.0,g=np.zeros_like(g),e=0.0)); A['r']+=w; A['g']+=w*g; A['e']+=w*t[i]*abs(o.G[i,j])**2; A['ce']=[(a,m,len(S)) for a,m,S in ce]
        # through_cell: z in the cell (a,3) or (a,1), the seven quantities
        d=o.d(i,Y,Z); dl=1-kind
        for a,m,S in ce:
            if a<=kind or m==2: continue
            fT,Pi=s_(S),proj(S,o.f[i]); Pj=proj(S,o.f[j]); v=10*np.array([len(S)/10,len(S)*p[i],re(o.ip(fT,fT)),re(o.ip(o.f[i],fT)),re(o.ip(Pi,Pi)),re(o.ip(o.f[j],fT)),re(o.ip(Pi,Pj))]); v=v if m==3 else v*(1,1,1,1,1,0,0); Tc[kind,a,m,d]+=w*(10-dl)*v
            if kind==0 and a==1 and m==3: wt[ty]=wt.get(ty,0)+w*np.array(list(v)+[10*re(o.ip(Pj,Pj)),10*len(S)*p[j]])
    # the second count starts with the edge (i,z), z in Y or Z, and then runs over j in V
    for X,Y,Z in permutations(range(3)):
        for i in range(10*X,10*X+10):
            d=o.d(i,Y,Z)
            for kind,a,V,W in ((0,1,X,Y),(0,2,X,Z),(1,2,Y,Z)):
                for z in range(10*W,10*W+10):
                    if not o.a[i,z]: continue
                    Pz=proj([z],o.f[i]); q=10*np.array([.1,p[i],p[z],re(o.F[i,z]),re(o.ip(Pz,Pz))])
                    for m in (1,3):
                        J=[j for j in range(10*V,10*V+10) if j!=i and bool(o.a[j,z])==(m==3)]; v=np.concatenate([len(J)*q,[0,0]])
                        if m==3: v[5]=sum(10*re(o.F[j,z]) for j in J); v[6]=sum(10*re(o.ip(Pz,proj([z],o.f[j]))) for j in J)
                        Ts[kind,a,m,d]+=v/60
    for k in Tc: R.add('267 my two counts agree',Tc[k],Ts[k],1,(n,k))
    # ---- types
    zero=lambda f:np.zeros((len(f),len(f)))
    for row in M.rows('G','model.py:profile:160'):
        ty=row.loc['name']; A=acc.get(ty); V=M.value(row,x); R.add('model:160',A['g'] if A else np.zeros_like(V),V,1,(n,ty))
    for l,ix in ((130,None),(131,1),(132,2)):
        seen=Counter()
        for row in M.rows('I','model.py:profile:%d'%l):
            ty=row.loc['name']; c=seen[ty]; seen[ty]+=1; A=acc.get(ty); want=0 if A is None else A['r'] if ix is None else (A['g'][ix,ix] if c==0 else 10*A['r']-9*A['g'][ix,ix]); R.add('model:%d'%l,want,M.value(row,x),1,(n,ty))
    for row in M.rows('I','model.py:profile:141'):
        ty=row.loc['name']; A=acc.get(ty); j=int(row.loc['j']); size=row.loc['size']; v=M.value(row,x)
        if A is None: R.add('model:141',0,v,1,(n,ty)); continue
        W=A['g'][j,j]; k=0 if len(row.form)==1 else 1; assert A['ce'][j-3][2]==size; R.add('model:141',W if k==0 else 10*size*A['r']-9*W,v,1,(n,ty))
    seen=Counter()
    for row in M.rows('I','model.py:profile:156'):
        ty=row.loc['name']; c=seen[ty]; seen[ty]+=1; A=acc.get(ty); a,k=c//2,c%2; v=M.value(row,x)
        if A is None: R.add('model:156',0,v,1,(n,ty)); continue
        roots=[b+1 for b in (0,1) if ty[0][b]==a]; cs=[q+3 for q,(b,_,_) in enumerate(A['ce']) if b==a]; mass=sum(A['g'][q,q] for q in roots+cs); nX=10-len(roots)-sum(A['ce'][q-3][2] for q in cs); rest=10*A['r']-mass; R.add('model:156',rest if k==0 else 10*nX*A['r']-9*rest,v,1,(n,ty,a,k))
    for line in ('model.py:profile:159','projections.py:identify:104','projections.py:grouped:171','projections.py:grouped:173','projections.py:sum_projections:188','projections.py:through_cell:265'):
        for row in M.rows('E',line): sc=M.scale(row,x); R.add('E '+line.split('.py')[0]+line[line.rindex(':'):],0,M.value(row,x),1,(n,)); R.r['E '+line.split('.py')[0]+line[line.rindex(':'):]][1]+=sc>1e-6
    seen=Counter()
    for row in M.rows('I','projections.py:pair_block:112'):
        ty=row.loc['key']; c=seen[ty]; seen[ty]+=1; A=acc.get(ty); R.add('projections:112',0 if A is None else 10*A['r']-9*A['g'][c+1,c+1]-A['g'][2-c,2-c],M.value(row,x),1,(n,ty))
    for row in M.rows('G','projections.py:edge_energies:274'): ty=parse(row.loc['p']); A=acc.get(ty); R.add('projections:274',np.zeros((2,2)) if A is None else np.array([[A['g'][2,2],A['g'][1,2]],[A['g'][1,2],A['e']]]),M.value(row,x),1,(n,ty))
    for row in M.rows('I','projections.py:edge_energies:275'): ty=parse(row.loc['p']); A=acc.get(ty); R.add('projections:275',0 if A is None else A['g'][1,1]-A['e'],M.value(row,x),1,(n,ty))
    # ---- grouped blocks: f_i, S_Y, S_Z, P_Y f_i, P_Z f_i and sums of f_j over the groups
    T=defaultdict(lambda:np.zeros((5,5))); Gc=defaultdict(lambda:defaultdict(lambda:np.zeros(6)))
    for r in o.roots():
        f=o.f[r.i]; L=[f,s_(r.NY),s_(r.NZ),o.P[r.Y]@f,o.P[r.Z]@f]; T[r.d]+=10/60*np.array([[re(o.ip(a,b)) for b in L] for a in L])
        for dest,W in ((0,r.X),(1,r.Y)):
            g=defaultdict(list)
            for j in range(10*W,10*W+10):
                if j==r.i: continue
                com=tuple(sum(bool(o.a[r.i,y] and o.a[j,y]) for y in range(10*c,10*c+10)) for c in (r.X,r.Y,r.Z)); g[bool(o.a[r.i,j]),com,o.d(j,r.Y,r.Z) if dest==0 else o.d(j,r.X,r.Z)].append(j)
            for k,S in g.items(): fs=s_(S); Gc[r.d,dest][k]+=10/60*np.array([re(o.ip(a,fs)) for a in L]+[re(o.ip(fs,fs))])
    seen=Counter()
    for row in M.rows('G','projections.py:grouped:177'):
        d=tuple(row.loc['d']); dest=seen[d]; seen[d]+=1; W=M.value(row,x); R.add('177 leading part',T[d],W[:5,:5],1,(n,d,dest)); D=W[5:,5:]; assert abs(D-np.diag(np.diag(D))).max()<1e-12
        stored=[tuple(W[:5,5+k])+(D[k,k],) for k in range(len(D))]; mine=[tuple(v) for v in Gc[d,dest].values()]; stored=[s for s in stored if max(map(abs,s))>1e-12]; mine=[s for s in mine if max(map(abs,s))>1e-12]; ok=len(stored)==len(mine); dev=0
        if ok:
            left=list(stored)
            for v in mine: k=min(range(len(left)),key=lambda k:max(abs(a-b) for a,b in zip(left[k],v))); dev=max(dev,max(abs(a-b) for a,b in zip(left.pop(k),v)))
        R.add('177 group columns, partner in '+'XY'[dest],1,1+dev if ok else 9,1,(n,d,dest,len(stored),len(mine)))
    # ---- through_cell:267 with two events of X: variables with colours (0,0) are the first count, those with (0,1) the second
    inv=M.inv; seen=defaultdict(list)
    for row in M.rows('E','projections.py:through_cell:267'):
        L=sum(c*x[q] for q,c in row.form.items() if inv[q][0]!='energy' and inv[q][0][0]==(0,0)); Rr=sum(c*x[q] for q,c in row.form.items() if inv[q][0]=='energy' or inv[q][0][0]==(0,1)); key=(row.loc['dest'],row.loc['a'],row.loc['mask'],tuple(row.loc['d'])); seen[key].append((L,Rr))
    for key,vals in seen.items():
        R.add('E 267 value',0,sum(abs(a+b) for a,b in vals),1,(n,key))
        if key[0]==0:            # stored rows are primitive multiples: compare up to the common factor of the row, each count must appear among mine
            w1,w2=Tc[key[0],key[1],key[2],key[3]],Ts[key[0],key[1],key[2],key[3]]
            for (L,Rr) in vals:
                if abs(Rr)<1e-12 and abs(L)<1e-12: R.add('E 267 sides',0,0,1,(n,key)); continue
                best=min(abs(abs(Rr)-abs(c*10*v)) for c in (1,.1,.5,.2,.05,.02) for v in w2); R.add('E 267 sides',1,1+best,1,(n,key))
if __name__=='__main__':
    M=Model(); R=Report()
    for n in [int(v) for v in sys.argv[1:]] or [3,1]: run3(n,M,R,n)
    R.show()
