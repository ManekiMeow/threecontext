"""The integer matrices used in the proofs of facts 1 to 7 (path statement; two events with two neighbours) and an exact check.  Python standard library only, no other file is read.

Reading.  psi, f_i, P f_i, T f_i are vectors of one Hilbert space: f_i the state-weighted vectors of some events i of two contexts B and C (for the path statement: two events of one context),
P the projection onto the third context A, T f_i the projection of f_i onto the other one of B and C.  [v,w] = 9 Re <v|w>, so [psi,psi] = 9 and t_i = [f_i,f_i] = 9 p_i.
entry(u,v) writes every inner product of these vectors as a linear form in free parameters; the rules are proved in REPORT.md, section 10.1:
  [psi,f_i]=[psi,P f_i]=[psi,T f_i]=[f_i,f_i]=t_i ;  [f_i,f_j]=0 for i,j in one context, and for non-adjacent i,j of B and C ;
  [f_i,P f_j]=[P f_i,P f_j], and this is 0 for adjacent i,j ;  [f_i,T f_j]=[T f_i,T f_j] in one context, [f_i,T f_j]=[f_i,f_j] in two contexts ;  [P f_i,T f_i]=0 ;
  t_i = sum of [f_i,f_j] over the neighbours j, if all neighbours of i in the other context belong to the list ('confined' events).
Check of a certificate: M is an integer matrix with positive leading principal minors (Bareiss elimination, integers only), and  sum_uv M_uv [u,v] - (stated form) = 0  as a linear form in the parameters."""
from collections import defaultdict
def minors(M):
    """leading principal minors, fraction-free"""
    n=len(M); A=[r[:] for r in M]; assert all(type(x) is int for r in M for x in r) and all(len(r)==n for r in M) and all(M[i][j]==M[j][i] for i in range(n) for j in range(n))
    prev=1; out=[]
    for k in range(n):
        out.append(A[k][k])
        if A[k][k]<=0: return out
        for i in range(k+1,n):
            for j in range(k+1,n): q,r=divmod(A[i][j]*A[k][k]-A[i][k]*A[k][j],prev); assert r==0; A[i][j]=q
        prev=A[k][k]
    return out
def lin(*terms):
    out=defaultdict(int)
    for c,f in terms:
        for k,v in f.items(): out[k]+=c*v
    return {k:v for k,v in out.items() if v}
class Pattern:
    def __init__(s,ctx,edges,free=(),confined=()):
        s.ctx=ctx; s.edges={frozenset(e) for e in edges}; s.free={frozenset(e) for e in free}; s.confined=set(confined)
    def t(s,i):
        if i in s.confined: return lin(*[(1,s.o(i,j)) for j in s.ctx if frozenset((i,j)) in s.edges])
        return {('t',i):1}
    def o(s,i,j):                    # [f_i,f_j], i and j in different contexts
        e=frozenset((i,j)); return {('o',)+tuple(sorted((i,j),key=str)):1} if e in s.edges or e in s.free else {}
    def entry(s,u,v):
        if u=='psi' and v=='psi': return {'one':9}
        if u=='psi': return s.t(v[1])
        if v=='psi': return s.t(u[1])
        (a,i),(b,j)=u,v; same=s.ctx[i]==s.ctx[j]; key=lambda n:{(n,)+tuple(sorted((i,j),key=str)):1}
        if a+b=='ff': return s.t(i) if i==j else {} if same else s.o(i,j)
        if a+b in ('fP','Pf','PP'): return {} if frozenset((i,j)) in s.edges else key('P')          # includes i=j: |P f_i|^2
        if a+b in ('fT','Tf') and not same: return s.o(i,j)
        if a+b in ('fT','Tf','TT') and same: return key('T')                                        # includes i=j: |T f_i|^2
        if a+b=='TT': return key('U')
        if i==j: return {}                                                                         # [P f_i,T f_i]
        return {('W',i,j) if a=='P' else ('W',j,i):1}
    def ip(s,x,y): return lin(*[(c*d,s.entry(u,v)) for u,c in x.items() for v,d in y.items()])
def trace(p,M,V): return lin(*[(M[i][j],p.ip(V[i],V[j])) for i in range(len(V)) for j in range(len(V))])
def full(low): L=[[int(x) for x in r.split()] for r in low.strip().split('\n')]; assert [len(r) for r in L]==list(range(1,len(L)+1)); return [[L[max(i,j)][min(i,j)] for j in range(len(L))] for i in range(len(L))]
def comb(*t):
    out={}
    for c,u in t: out[u]=out.get(u,0)+c
    return out

# 1. two events x, z of one context X without a path x - Y - Z - z.  P = projection onto Y, T = projection onto Z here.
PATH_A=[[272,549,-1193,-892],[549,1109,-2409,-1801],[-1193,-2409,5234,3913],[-892,-1801,3913,2926]]          # psi, x+z, Px+Tz, Tx+Pz
PATH_B=[[433,-518,-1125],[-518,620,1346],[-1125,1346,2926]]                                                      # x-z, Px-Tz, Tx-Pz
def path():
    p=Pattern({'x':'X','z':'X'},[]); f=lambda i:('f',i); P=lambda i:('P',i); T=lambda i:('T',i)
    U=[comb((1,'psi')),comb((1,f('x')),(1,f('z'))),comb((1,P('x')),(1,T('z'))),comb((1,T('x')),(1,P('z')))]; W=[comb((1,f('x')),(-1,f('z'))),comb((1,P('x')),(-1,T('z'))),comb((1,T('x')),(-1,P('z')))]
    lhs=lin((1,trace(p,PATH_A,U)),(1,trace(p,PATH_B,W))); goal=lin((272,p.entry('psi','psi')),(-1530,p.t('x')),(-1530,p.t('z')),(9228,p.entry(P('x'),T('z'))))
    return lhs,goal,[PATH_A,PATH_B]
def squares():
    """the two squares of inputs.md: u=(x,(2P-1)x,(2T-1)x), v=(z,(2T-1)z,(2P-1)z)"""
    p=Pattern({'x':'X','z':'X'},[]); f=lambda i:('f',i); r=lambda a,i:comb((2,(a,i)),(-1,f(i))); u=[comb((1,f('x'))),r('P','x'),r('T','x')]; v=[comb((1,f('z'))),r('T','z'),r('P','z')]; b,a=(847,1017,765),(539,369,765)
    add=lambda w,q,s_:comb(*[(q[k]*c,n) for k in range(3) for n,c in w[0][k].items()],*[(s_*q[k]*c,n) for k in range(3) for n,c in w[1][k].items()]); R,S=add((u,v),b,1),add((u,v),a,-1)
    assert p.ip(R,{'psi':1})==lin((2629,p.t('x')),(2629,p.t('z'))) and not lin((1,p.ip(R,R)),(1,p.ip(S,S)),(-1228250,p.t('x')),(-1228250,p.t('z')),(-7185024,p.entry(('P','x'),('T','z'))))
    assert 1228250*45<8*2629**2; print('two squares for the path statement: identity exact; bound 1228250/6911641 = %.8f < 8/45 = %.8f'%(1228250/2629**2,8/45))
# 2. x, y in C, b, e in B; x sees only e, y sees only b and e
TWO=full("""465
243 3398
-574 2694 3722
1148 -207 -1750 3668
1186 304 -2444 1961 4818
-2150 496 3143 -7249 -3086 14498
-2528 -510 5040 -4669 -9522 7755 19044
-956 -2111 -1397 -3656 541 7752 0 7312
-1191 -4106 -703 -532 -5298 0 10025 -9 10596""")                                                                  # psi, x, y, b, e, Pb, Pe, Tb, Te
def two():
    p=Pattern({'x':'C','y':'C','b':'B','e':'B'},[('x','e'),('y','b'),('y','e')],(),('x','y')); f=lambda i:('f',i); P=lambda i:('P',i); T=lambda i:('T',i)
    V=[comb((1,v)) for v in ('psi',f('x'),f('y'),f('b'),f('e'),P('b'),P('e'),T('b'),T('e'))]; d=lin((1,p.t('x')),(1,p.t('y'))); u=lin((1,p.t('b')),(1,p.t('e'))); c=p.entry(P('x'),P('b'))
    return trace(p,TWO,V),lin((31*15,p.entry('psi','psi')),(-31*120,d),(-31*8,u),(31*32,c)),[TWO]
if __name__=='__main__':
    squares()
    for name,(lhs,goal,Ms) in (('path statement: <A,Gram>+<B,Gram> = 272*9 - 1530 (t_x+t_z) + 9228 [Px,Tz]',path()),('two events: <M,Gram> = 31 (135-120d-8u+32c)',two())):
        d=lin((1,lhs),(-1,goal)); m=[minors(M) for M in Ms]; assert not d and all(x>0 for y in m for x in y) and all(len(y)==len(M) for y,M in zip(m,Ms))
        print(name); print('   identity holds coefficient by coefficient (%d parameters); leading minors positive:'%len(set(lhs)|set(goal)),m)
