"""RESULTS.md section 5.21: threshold examples and the K4 amplitude identity.

Part 1 (exact supports, floating-point overlaps):
  * five real bases of R^8 (Mermin's pentagram with X and Z) with no pairwise non-orthogonal transversal;
  * six bases of C^4 (Peres-Mermin square) with none; every five of them have one;
  * the identity K = D + Sq for the four-cycle amplitude on sub-families with many orthogonalities.
Part 2: 61 real unit vectors in R^20 (three completed H33 contexts and the GHZ state) such that
  every four of them contain an orthogonal pair.
Part 3 (Erdos's problem, alpha(d,t) = most vectors with an orthogonal pair among any t+1):
  * KS sets in which every ray lies in the same number of bases (21 rays in C^6, 18 and 24 rays in R^4,
    40 rays in R^8): number of bases, rays per basis count, largest set of pairwise non-orthogonal rays;
  * the 42 real vectors in R^12 obtained from the 21 rays and their multiples by i;
  * integer program: among the rays with coordinates in {0,+-1} in R^3 and R^4, the largest set with an
    orthogonal pair among any four has 3d members (needs scipy; about half a minute).
Run: python3 ks/thresholds.py
"""
import numpy as np, itertools as it
X=np.array([[0,1],[1,0]],complex); Z=np.diag([1,-1]).astype(complex); I=np.eye(2,dtype=complex)
def kron(*a):
    m=np.eye(1,dtype=complex)
    for x in a: m=np.kron(m,x)
    return m
def joint_basis(ops):
    # joint eigenbasis of commuting +-1 observables (rank-1 joint eigenspaces)
    n=ops[0].shape[0]; vecs=[]
    for s in it.product([1,-1],repeat=len(ops)):
        P=np.eye(n,dtype=complex)
        for o,e in zip(ops,s): P=P@(np.eye(n)+e*o)/2
        if abs(np.trace(P))>1e-9:
            w,v=np.linalg.eigh(P); vecs.append(v[:,-1])
    B=np.array(vecs).T
    assert B.shape==(n,n) and np.allclose(B.conj().T@B,np.eye(n))
    return B
def cliques(bases,tol=1e-9):
    m=len(bases); D=bases[0].shape[0]
    adj={(k,l):abs(bases[k].conj().T@bases[l])>tol for k in range(m) for l in range(m) if k<l}
    cnt=0
    def rec(k,ch):
        nonlocal cnt
        if k==m: cnt+=1; return
        for x in range(D):
            if all(adj[(j,k)][ch[j],x] for j in range(k)): rec(k+1,ch+[x])
    rec(0,[]); return cnt
# Mermin pentagram, real version (X,Z), D=8
XXX=kron(X,X,X); XZZ=kron(X,Z,Z); ZXZ=kron(Z,X,Z); ZZX=kron(Z,Z,X)
X1,X2,X3=kron(X,I,I),kron(I,X,I),kron(I,I,X); Z1,Z2,Z3=kron(Z,I,I),kron(I,Z,I),kron(I,I,Z)
pent=[joint_basis(o) for o in ([X1,X2,X3],[X1,Z2,Z3],[Z1,X2,Z3],[Z1,Z2,X3],[XXX,XZZ,ZXZ])]
print('pentagram K5 count',cliques(pent))
for sub in it.combinations(range(5),4): print(' 4 of 5',sub,'K4 count',cliques([pent[i] for i in sub]))
# Peres-Mermin square, D=4: rows and columns
XI,IX,XX=kron(X,I),kron(I,X),kron(X,X); ZI,IZ,ZZ=kron(Z,I),kron(I,Z),kron(Z,Z); XZ,ZX=kron(X,Z),kron(Z,X); YY=XZ@ZX
sq=[joint_basis(o) for o in ([XI,IX],[IZ,ZI],[XZ,ZX],[XI,IZ],[IX,ZI],[XX,ZZ])]
print('square K6 count',cliques(sq))
for r in (5,4):
    print(' min K%d count over %d-subfamilies'%(r,r),min(cliques([sq[i] for i in s]) for s in it.combinations(range(6),r)))
# identity K = D + Sq on a 4-subfamily with many orthogonalities
def KSq(B):
    D=B[0].shape[0]; ip=lambda k,l:B[k].conj().T@B[l]
    U12,U23,U34,U41,U13,U24=ip(0,1),ip(1,2),ip(2,3),ip(3,0),ip(0,2),ip(1,3)
    K=Sq=0
    for a,b,c,d in it.product(range(D),repeat=4):
        C=U12[a,b]*U23[b,c]*U34[c,d]*U41[d,a]
        ac=abs(U13[a,c])>1e-9; bd=abs(U24[b,d])>1e-9
        if ac and bd: K+=C
        if (not ac) and (not bd): Sq+=C
    return K,Sq
for name,B in (('pent 0123',pent[:4]),('pent 0124',[pent[i] for i in (0,1,2,4)]),('square 0134',[sq[i] for i in (0,1,3,4)])):
    K,Sq=KSq(B); print(name,'K=%.6f%+.6fi'%(K.real,K.imag),'D+Sq=%.6f%+.6fi'%((B[0].shape[0]+Sq).real,Sq.imag))

# ---- Part 2: 61 real vectors in R^20 with an orthogonal pair among any four ----
rng=np.random.default_rng(1)
pts=[(x,y) for x in range(3) for y in range(3)]
lines=[]
for (dx,dy) in [(1,0),(0,1),(1,1),(1,2)]:
    seen=set()
    for p in pts:
        L=frozenset(((p[0]+t*dx)%3,(p[1]+t*dy)%3) for t in range(3))
        if L not in seen: seen.add(L); lines.append(((dx,dy),L))
assert len(lines)==12
n=33; G=np.eye(n)
A=range(9); Bc=range(9,21); Cc=range(21,33)
for i,p in enumerate(pts):
    for j,(d,L) in enumerate(lines):
        if p in L:
            for off in (9,21): G[i,off+j]=G[off+j,i]=1/np.sqrt(12)
for j,(d1,L1) in enumerate(lines):
    for k,(d2,L2) in enumerate(lines):
        if d1==d2 and L1!=L2: G[9+j,21+k]=G[21+k,9+j]=0.5
w,v=np.linalg.eigh(G); keep=w>1e-9; assert keep.sum()==20
Vv=(v[:,keep]*np.sqrt(w[keep])).T            # 20 x 33 real, columns = events
psi=Vv[:,:9].sum(1)/3; assert abs(psi@psi-1)<1e-9
def complete(cols):
    S=Vv[:,cols]; assert np.allclose(S.T@S,np.eye(len(cols)))
    Q,_=np.linalg.qr(np.hstack([S,rng.standard_normal((20,20-len(cols)))]))
    R=Q[:,len(cols):]; R=R@np.linalg.qr(rng.standard_normal((R.shape[1],)*2))[0]
    Bm=np.hstack([S,R]); assert np.allclose(Bm.T@Bm,np.eye(20)); return Bm
B=[complete(list(c)) for c in (A,Bc,Cc)]
rays=np.hstack(B+[psi[:,None]])               # 61 columns
N=abs(rays.T@rays)>1e-9; np.fill_diagonal(N,False)
print('rays',rays.shape[1],'real',np.isrealobj(rays))
print('neighbours of psi per basis',[int(N[60,20*k:20*k+20].sum()) for k in range(3)])
bad=0
for q in it.combinations(range(61),4):
    if all(N[i,j] for i,j in it.combinations(q,2)): bad+=1
print('4-sets with no orthogonal pair:',bad)
tri=sum(1 for a in range(20) for b in range(20,40) for c in range(40,60) if N[a,b] and N[b,c] and N[a,c])
print('triangles among the three bases:',tri)

# ---------------- Part 3: regular KS sets as nearly orthogonal sets ----------------
def nonorth(R):
    G=abs(R.conj()@R.T)>1e-9; np.fill_diagonal(G,False); return G
def max_clique(G):
    best=[0]
    def ext(sz,cand):
        best[0]=max(best[0],sz)
        if sz+len(cand)<=best[0]: return
        for i,v in enumerate(cand): ext(sz+1,[u for u in cand[i+1:] if G[v][u]])
    ext(0,list(range(len(G)))); return best[0]
def all_bases(R):
    n,d=R.shape; O=~nonorth(R); np.fill_diagonal(O,False); res=[]
    def ext(cl,cand):
        if len(cl)==d: res.append(tuple(cl)); return
        for i,v in enumerate(cand): ext(cl+[v],[u for u in cand[i+1:] if O[v][u]])
    ext([],list(range(n))); return res
def canon_rays(vs):
    out=[]
    for v in vs:
        v=np.array(v,complex); v=v/np.linalg.norm(v)
        if not any(abs(abs(np.vdot(u,v))-1)<1e-9 for u in out): out.append(v)
    return np.array(out)
def report(name,R):
    n,d=R.shape; B=all_bases(R); deg=np.zeros(n,int)
    for b in B:
        for v in b: deg[v]+=1
    w=max_clique(nonorth(R)); t=-(-n//d)-1
    assert len(set(deg))==1 and w<=t and n>t*d
    print(f'{name}: d={d} rays={n} bases={len(B)} r={deg[0]} largest pairwise non-orthogonal set={w}, so alpha({d},{t})>={n}>{t*d}')
    return R
om=np.exp(2j*np.pi/3); ch={'0':0,'1':1,'w':om,'W':om**2}
B21=["100000 010000 001000 000100 000010 000001","100000 001111 0101wW 0110Ww 01wW01 01Ww10",
     "010000 001111 1001Ww 1010wW 10Ww01 10wW10","001000 0101wW 1001Ww 110011 wW0101 Ww0110",
     "000100 0110Ww 1010wW 110011 Ww1001 wW1010","000010 01wW01 10Ww01 wW0101 Ww1001 111100",
     "000001 01Ww10 10wW10 Ww0110 wW1010 111100"]
R21=report('21 rays (Lisonek et al.)',canon_rays([[ch[c] for c in v] for b in B21 for v in b.split()]))
def parse(v):
    out=[];i=0
    while i<len(v):
        if v[i]=='-': out.append(-int(v[i+1])); i+=2
        else: out.append(int(v[i])); i+=1
    return out
B18=["0001 0010 1100 1-100","0001 0100 1010 10-10","1-11-1 1-1-11 1100 0011","1-11-1 1111 10-10 010-1","0010 0100 1001 100-1",
     "1-1-11 1111 100-1 01-10","11-11 111-1 1-100 0011","11-11 -1111 1010 010-1","111-1 -1111 1001 01-10"]
report('18 rays (Cabello et al.)',canon_rays([parse(v) for b in B18 for v in b.split()]))
report('24 rays (Peres; F4)',canon_rays([v for v in it.product([0,1,-1],repeat=4) if sum(map(abs,v)) in (1,2,4)]))
report('40 rays (pentagram)',canon_rays([b[:,j] for b in pent for j in range(8)]))
X42=np.vstack([np.hstack([R21.real,R21.imag]),np.hstack([(1j*R21).real,(1j*R21).imag])])
G42=nonorth(X42)
assert np.linalg.matrix_rank(X42)==12 and abs(X42@X42.T-np.eye(42)).max()<1-1e-9
print('42 real vectors in R^12: 4-sets with no orthogonal pair:',
      sum(1 for q in it.combinations(range(42),4) if all(G42[a][b] for a,b in it.combinations(q,2))))
try:
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import lil_matrix
    for d in (3,4):
        R=canon_rays([v for v in it.product([0,1,-1],repeat=d) if any(v)]); n=len(R); G=nonorth(R)
        K4=[q for q in it.combinations(range(n),4) if all(G[a][b] for a,b in it.combinations(q,2))]
        A=lil_matrix((len(K4),n))
        for r_,q in enumerate(K4):
            for v in q: A[r_,v]=1
        res=milp(-np.ones(n),constraints=LinearConstraint(A.tocsr(),-np.inf,3),integrality=np.ones(n),bounds=Bounds(0,1))
        print(f'rays with coordinates in {{0,+-1}} in R^{d}: {n} rays, largest set with an orthogonal pair among any four: {round(-res.fun)} (optimal: {res.status==0}); 3d={3*d}')
except ImportError:
    print('scipy not available: integer program skipped')
