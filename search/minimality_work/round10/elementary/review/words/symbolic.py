"""Every row of this part rebuilt from the derivation (own code, only the names of the variables are taken from the model) and compared with the stored row, integer by integer.
Covers all rows, also those that no graph of the tests meets."""
import sys; W0='/tmp/claude-0/s/787916103361/scratchpad/review'; sys.path[:0]=[W0,W0+'/words']
from names import *
# ------------------------------------------------------------------ averages over the roots of class d (weight 1/60 per order of contexts and root)
r,t10,q,w,K,U,k,Bn={},{},{},{},{},{},{},{}
for d in D:
    S=[t for t in SAME if degs(t)[0]==d]; E=[t for t in EDGE if degs(t)[0]==d]; f=lambda t:var(TYPE[t][0],TYPE[t][1])        # 10 p of the root is variable 0 or 1 of the representative
    r[d]=lin(*[(1,var(TYPE[t][0],'r')) for t in S]); t10[d]=lin(*[(1,f(t)) for t in S])                                   # [1], [10 p]
    sq=lambda t:var('d19','square',tuple(sorted(degs(t)))); q[d]=lin(*[(10,sq(t)) for t in E]); w[d]=lin(*[(10,var('energy',t[2])) for t in E])          # [|Bg|^2], [10 p |Bg|^2]
    nb=[t for t in S if t[2][1][2]]; nc=[t for t in S if t[2][1][2] and t[2][2][2]]
    K[d]=lin((1,var('four','diag',d)),*[(9,var('four','norm',(0,lab(t)[0]),lab(t)[1])) for t in nb])                      # [|A B g|^2]
    U[d]=lin((1,var('four','diag_mix',mn(d))),*[(9,var('four','mix',(0,lab(t)[0]))) for t in nc])                          # [Re <ABg, ACg>]
    k[d]=lin(*[(9,var('four','path_mix',(0,lab(t)[0]),lab(t)[1])) for t in nb])                                             # [Re sum_{j in A, j not i} <g|B|g_j><g_j|4E^2|g>]
    Bn[d]=lin(*[(9,var('four','path_norm',(0,lab(t)[0]))) for t in S])                                                      # [sum_{j not i} |<g_j|4E^2|g>|^2]
C={d:var('four','C',d) for d in D}; X={d:var('four','X',mn(d)) for d in D}; uz={d:var('four','comm_uz',d) for d in D}; uw={d:var('four','comm_uw',d) for d in D}
def reduce(u):
    v=''
    for c in u:
        if v[-1:]!=c: v+=c
    v=v.strip('a'); return min(v,v[::-1])
sw=lambda u:u.translate(str.maketrans('bc','cb'))
def word(d,u):
    """[Re <g|u|g>]"""
    u=reduce(u); (d,u)=min((d,u),(rev(d),reduce(sw(u)))); e=rev(d)
    if u=='bc': return ZERO                                                                                                # Bg and Cg are orthogonal
    known={'':r[d],'b':q[d],'c':q[e],'bab':K[d],'cac':K[e],'bac':U[d],'bcb':C[d],'cbc':C[e],'bcbc':X[d]}
    return known[u] if u in known else var('four','word',d,u)
def mom(d,x,P,y):
    """[Re <x g | P | y g>] for a polynomial P = {word: coefficient}"""
    return lin(*[(c,word(d,x[::-1]+m+y)) for m,c in P.items()])
def poly_mul(P,Q):
    R=Counter()
    for a,x in P.items():
        for b,y in Q.items(): R[a+b]+=x*y
    return dict(R)
F1={'a':1,'b':1,'c':1}; S1={**{x:2 for x in 'abc'},'':-3}; T=poly_mul(S1,S1)                                               # (2F-3)^2
ONE={'':1}
def cyc(u):
    w='a'+u; L=[]
    for i in range(len(w)):
        v=w[i:]+w[:i]
        for z in (v,v[::-1]):
            m={}; L.append(tuple(m.setdefault(c,len(m)) for c in z))
    return min(L)
# ------------------------------------------------------------------ comparison
done=Counter()
def same(line,row,form):
    kind=line[0]
    if kind=='G': assert len(form)==len(row.form),(line,row.loc.get('d'),len(form),len(row.form)); a=[[clean(e) for e in z] for z in form]; b=[[clean(e) for e in z] for z in row.form]
    else: a,b=clean(form),clean(row.form)
    assert a==b,(line,row.index,row.loc.get('d'),a if kind!='G' else [(i,j,a[i][j],b[i][j]) for i in range(len(a)) for j in range(len(a)) if a[i][j]!=b[i][j]][:2],b if kind!='G' else ''); done[line]+=1
def sym(n,f): return [[f(min(i,j),max(i,j)) for j in range(n)] for i in range(n)]
EC,RW='edge_commutator.py:build:%d','rootwords.py:%s'
# line 68: edges between the classes d <= h
GE={d:[[Form() for _ in range(5)] for _ in range(5)] for d in D}; fl=(0,1,2,4,3); sg=(1,1,1,-1,-1); edge={tuple(degs(t)):t for t in EDGE}; B68={}
def edges(d,h):
    """10 [sum over neighbours j in B of class h of conj(c) c^T], c = <g_j| g, sqrt(p) psi, U, V, z>, for the root class d (d <= h: variables; d > h: by reversing the edge)"""
    if d>h: g=edges(h,d); return [[lin((sg[i]*sg[j],g[fl[i]][fl[j]])) for j in range(5)] for i in range(5)]
    def entry(i,j):
        if (i,j)==(0,0): return lin((100,var('d19','square',(d,h))))
        if (i,j)==(0,1): return lin((10,var(TYPE[edge[d,h]][0],'x')))
        if (i,j)==(1,1): return lin((2,var('d19','half_product',(d,h))))
        s=1
        if d==h and ('four','edge_comm',d,h,i,j) not in ids: s=sg[i]*sg[j]; i,j=sorted((fl[i],fl[j]))
        return lin((10*s,var('four','edge_comm',d,h,i,j)))
    return sym(5,entry)
for (d,h) in edge: 
    B68[d,h]=edges(d,h)
    for i in range(5):
        for j in range(5): GE[d][i][j].plus(B68[d,h][i][j])
R=M.rows('G',EC%68); assert len(R)==sum(d<=h for d,h in edge)
for x in R: same(('G',EC%68),x,B68[x.loc['d'],x.loc['h']])
# lines 82-85
for l,want in ((82,lambda d:[lin((40,uz[d]),(40,uw[d]),(-10,k[d]),(9,w[d]),(-9,t10[d]))]),(83,lambda d:[lin((1,GE[d][0][2]),(-10,q[d]),(10,K[d])),lin((1,GE[d][0][3]),(10,U[d])),lin((1,GE[d][0][4]),(-10,C[d]))])):
    cnt=Counter()
    for x in M.rows('E',EC%l): d=x.loc['d']; same(('E',EC%l),x,want(d)[cnt[d]]); cnt[d]+=1
    assert set(cnt)==set(D)
(x,)=M.rows('E',EC%84); same(('E',EC%84),x,lin(*[(10,uz[d]) for d in D],*[(-10,X[d]) for d in D])); (x,)=M.rows('E',EC%85); same(('E',EC%85),x,lin(*[(10,uw[d]) for d in D],*[(-10,X[d]) for d in D]))
# line 107: Gram matrix of g, sqrt(p) psi, U, V, z, w after removing the neighbours in B and in C
def b107(d):
    e=rev(d); h,j=GE[d],GE[e]; m=lambda *t:lin(*[(10*c,f) for c,f in t]); perm=(0,1,3,2,5)
    G={(0,0):m((1,r[d]),(-1,q[d]),(-1,q[e])),(0,1):lin((-1,t10[d])),(0,2):m((-1,q[d]),(1,K[d]),(1,U[d])),(0,3):m((-1,q[e]),(1,K[e]),(1,U[d])),(0,4):m((-1,C[d])),(0,5):m((-1,C[e])),
       (1,1):lin((1,t10[d])),(1,2):ZERO,(1,3):ZERO,(1,4):lin((1,t10[d])),(1,5):lin((1,t10[d])),(2,2):m((1,q[d]),(-1,K[d])),(2,3):m((-1,U[d])),(2,4):m((1,C[d]),(-1,uz[d])),(2,5):m((-1,uw[d])),
       (3,3):m((1,q[e]),(-1,K[e])),(3,4):m((-1,uw[e])),(3,5):m((1,C[e]),(-1,uz[e])),(4,4):m((1,C[d])),(4,5):m((1,X[d])),(5,5):m((1,C[e]))}
    G={a:lin((1,f)) for a,f in G.items()}
    for a in range(1,5):
        for b in range(a,5): G[a,b].plus(h[a][b],-1); G[tuple(sorted((perm[a],perm[b])))].plus(j[a][b],-1)
    return sym(6,lambda a,b:G[a,b])
for x in M.rows('G',EC%107): same(('G',EC%107),x,b107(x.loc['d']))
# line 120: w, sqrt(p) psi, U, V, z on the non-neighbours in B; line 134: g, v, U, V, z orthogonal to B
def b120(d):
    e=rev(d); h=GE[d]; m=lambda *t:lin(*[(10*c,f) for c,f in t]); ne=lambda i,j:lin((10,var('four','nonedge_comm',d,i,j)))
    G={(0,0):m((1,C[e])),(0,1):t10[d],(0,2):m((-1,uw[d])),(0,3):m((1,C[e]),(-1,uz[e])),(0,4):m((1,X[d])),(1,1):lin((1,t10[d]),(-1,h[1][1])),(1,2):lin((-1,h[1][2])),(1,3):lin((-1,h[1][3])),(1,4):lin((1,t10[d]),(-1,h[1][4]))}
    return sym(5,lambda i,j:G[i,j] if i<2 else ne(i,j))
NN={d:b120(d) for d in D}
for x in M.rows('G',EC%120): same(('G',EC%120),x,NN[x.loc['d']])
def b134(d):
    e=rev(d); h=GE[d]; n=NN[d]; m=lambda *t:lin(*[(10*c,f) for c,f in t])
    G={(0,0):m((1,r[d]),(-1,q[d])),(0,1):m((1,q[e])),(0,2):m((1,K[d]),(-1,q[d])),(0,3):m((1,U[d])),(0,4):m((-1,C[d])),(1,1):m((1,q[e]),(-1,C[e])),(1,2):m((1,uw[d]),(-1,U[d])),(1,3):m((1,q[e]),(-1,K[e]),(-1,C[e]),(1,uz[e])),(1,4):m((-1,X[d])),
       (2,2):m((1,q[d]),(-1,K[d])),(2,3):m((-1,U[d])),(2,4):m((1,C[d]),(-1,uz[d])),(3,3):m((1,q[e]),(-1,K[e])),(3,4):m((-1,uw[e])),(4,4):m((1,C[d]))}
    return sym(5,lambda i,j:lin((1,G[i,j]),(-1,h[i][j]),(-1,n[i][j])) if i>1 else G[i,j])
for x in M.rows('G',EC%134): same(('G',EC%134),x,b134(x.loc['d']))
for i,x in enumerate(M.rows('E',EC%139)): same(('E',EC%139),x,lin(*[(c,NN[d][i][j]) for d in D for c,j in ((1,3),(1,4),(-1,0))]))
(x,)=M.rows('E',EC%140); same(('E',EC%140),x,lin(*[(c,NN[d][i][j]) for d in D for c,i,j in ((1,3,3),(-1,4,4),(2,0,4),(-1,0,0))]))
# ------------------------------------------------------------------ rootwords.py
W3=['','b','c','ab','cb','ac','bc','bab','cab','acb','bcb','bac','cac','abc','cbc']; W2=W3[:7]; per=lambda W,f:[[f(x,y) for y in W] for x in W]; cnt=Counter()
for x in M.rows('G',RW%'matrix:136'):
    d=x.loc['d']; n=cnt[d]; cnt[d]+=1; t=t10[d]; assert d<=rev(d)
    if n==0: g=per(W3,lambda a,b:lin((10,mom(d,a,ONE,b)),(-1,t)))                                                       # 10 <x|(1-psi psi*)|y>
    elif n==1: g=per(W2,lambda a,b:lin((410,mom(d,a,ONE,b)),(-200,mom(d,a,F1,b)),(19,t)))                              # 200 <x|(41/20-F+(19/20) psi psi*)|y>
    elif n<5: g=per((['','ab','ac'],['b','bc'],['c','cb'])[n-2],lambda a,b:lin((10,mom(d,a,ONE,b)),(-10,mom(d,a,T,b)),(8,t)))      # 10 <x|(1-psi psi*-4E^2)|y>
    else: g=per(['b','c'],lambda a,b:lin((sum(d),mom(d,a,ONE,b)),(-1,mom(d,a,T,b))))
    same(('G',RW%'matrix:136'),x,g)
assert set(cnt.values())=={6} and len(cnt)==24
for l,f in (('root:161',lambda d,s,o,h:lin((1,mom(d,s,T,s)),(-1,q[o]))),('root:163',lambda d,s,o,h:lin((h,q[o]),(-1,mom(d,s,T,s)))),
            ('root:164',lambda d,s,o,h:lin((10-h,mom(d,s+sw(s),ONE,s+sw(s))),(-1,mom(d,s+sw(s),T,s+sw(s))))),
            ('root:167',lambda d,s,o,h:lin((10*h,q[o]),(-72,var('four','qm',o,1)),(-10,mom(d,s,T,s)),(9,t10[d]))),
            ('root:169',lambda d,s,o,h:lin((10,mom(d,'',T,'a'+s)),(-9,t10[d]),(-10,k[o]),(-10,q[o]),(9,w[o])))):
    kind='E' if l in('root:161','root:169') else 'I'; seen=set()
    for x in M.rows(kind,RW%l):
        d,s=x.loc['d'],x.loc['side']; o=d if s=='b' else rev(d); assert d<=rev(d) and (d,s) not in seen; seen.add((d,s)); same((kind,RW%l),x,f(d,s,o,o[0]))
        assert (o[0]==1)==(l=='root:161') or l not in('root:161','root:163')
    print(l,'classes and sides',len(seen))
for x in M.rows('E',RW%'root:176'):
    d=x.loc['d']; same(('E',RW%'root:176'),x,lin((100,mom(d,'',T,'')),(400,mom(d,'',T,'abc')),(400,mom(d,'',T,'acb')),(-810,t10[d]),(-100,Bn[d]),(-100,r[d]),(180,t10[d]),(-162,var('d19','half_second',d))))
# line 195: sums over all classes of cyclically equivalent words
used={n[3] for n in ids if isinstance(n,tuple) and n[:2]==('four','word')}|{'','b','c','bc','bab','cac','bac','bcb','cbc','bcbc'}; cl={}; rows=[]; MOM=lambda u:lin(*[(1,word(d,u)) for d in D])
for u in sorted(used):
    c=cyc(u)
    if c in cl:
        f=lin((1,MOM(u)),(-1,cl[c][1]))
        if clean(f): rows.append((cl[c][0],u,f))
    else: cl[c]=(u,MOM(u))
R=M.rows('E',RW%'build:195'); assert len(R)==len(rows)
for x,(u0,u,f) in zip(R,rows): assert x.loc['u']==u; same(('E',RW%'build:195'),x,f)
print('line 195: classes of cyclic words',len(cl),'rows',[(a,b) for a,b,_ in rows])
for l,a,b in (('link:224',uz,'bacb'),('link:225',uw,'babc')):
    for x in M.rows('E',RW%l): d=x.loc['d']; same(('E',RW%l),x,lin((10,a[d]),(-10,word(d,b))))
LEFT={2:{'b':1,'ab':-1},3:{'c':1,'ac':-1},4:{'cb':1}}
for x in M.rows('E',RW%'link:238'):
    d,i,j=x.loc['d'],x.loc['i'],x.loc['j']; same(('E',RW%'link:238'),x,lin((1,GE[d][i][j]),(1,NN[d][i][j]),*[(-10*a*b,word(d,y[::-1]+'b'+z)) for y,a in LEFT[i].items() for z,b in LEFT[j].items()]))
# line 219: g_k, k in A without the root: columns b g, c g, cb g, bc g, and one column per class of partners
for x in M.rows('G',RW%'pairs:219'):
    d=x.loc['d']; assert d<=rev(d); g={}
    for t in SAME:
        if degs(t)[0]!=d: continue
        n=t[2]; key=(min(n[1][2],2),min(n[2][2],2),n[1][0]==0,n[2][0]==0); col=g.setdefault(key,[Form() for _ in range(5)])
        for a,b in zip(col,column(t)): a.plus(b,9)
    Y=['b','c','cb','bc']; top=per(Y,lambda a,b:word(d,a[::-1]+'a'+b)); dg={(0,0):var('four','diag',d),(1,1):var('four','diag',rev(d)),(0,1):var('four','diag_mix',d),(1,0):var('four','diag_mix',d)}
    top=[[lin((1,top[i][j]),(-1,dg.get((i,j),ZERO))) for j in range(4)] for i in range(4)]; fz=lambda c:tuple(tuple(sorted(clean(e).items())) for e in c)
    F=x.form; m=len(F)-4; assert [[clean(e) for e in z[:4]] for z in F[:4]]==[[clean(e) for e in z] for z in top] and m==len(g)
    a=Counter(fz([F[i][4+j] for i in range(4)]+[F[4+j][4+j]]) for j in range(m)); b=Counter(fz(c) for c in g.values()); assert a==b,(d,len(a),len(b))
    assert all(clean(F[4+i][4+j])=={} for i in range(m) for j in range(m) if i!=j) and all(clean(F[4+j][i])==clean(F[i][4+j]) for i in range(4) for j in range(m)); done['G',RW%'pairs:219']+=1
tot=M.lines(); print('rows rebuilt and equal to the stored rows:')
for l in sorted(tot):
    if 'edge_comm' in l[1] or 'rootwords' in l[1]: print('  ',l[0],l[1],done[l],'of',tot[l]); assert done[l]==tot[l]
# ------------------------------------------------------------------ the short forms printed in REPORT.md are the same rows
c2=Counter()
def equal(line,row,form,name): assert (clean(form)==clean(row.form) if line[0]!='G' else [[clean(e) for e in z] for z in form]==[[clean(e) for e in z] for z in row.form]),(name,row.loc.get('d')); c2[name]+=1
bacb,babc=lambda d:word(d,'bacb'),lambda d:word(d,'babc')                               # a_d, b_d
for l,f in (('root:163',lambda d,s,o:lin((o[0]-1,q[o]),(-8,bacb(o)))),('root:164',lambda d,s,o:lin((9-o[0],C[rev(o)]),(-8,word(o,'cbacbc')))),
            ('root:167',lambda d,s,o:lin((10*(o[0]-1),q[o]),(-72,var('four','qm',o,1)),(-80,bacb(o)),(9,t10[d]))),('root:169',lambda d,s,o:lin((40,bacb(o)),(40,babc(o)),(-10,k[o]),(-9,t10[d]),(9,w[o]))),('root:161',lambda d,s,o:lin((8,bacb(o))))):
    kind='E' if l in('root:161','root:169') else 'I'
    for x in M.rows(kind,RW%l): d,s=x.loc['d'],x.loc['side']; equal((kind,l),x,f(d,s,d if s=='b' else rev(d)),l)
for x in M.rows('E',RW%'root:176'): d=x.loc['d']; equal(('E',''),x,lin((1600,word(d,'bcacb')),(1600,word(d,'cbabc')),(3200,word(d,'bcabc')),(-630,t10[d]),(-100,Bn[d]),(-162,var('d19','half_second',d))),'root:176')
cnt=Counter(); mir=lambda u:u[::-1]
for x in M.rows('G',RW%'matrix:136'):
    d=x.loc['d']; n=cnt[d]; cnt[d]+=1; e=rev(d)
    if n in (2,3,4):                                                                     # x, y in the span of the context X:  8 t - 40 ( [<Yx|Zy>] + [<Zx|Yy>] )
        X_='abc'[n-2]; Y_,Z_=[c for c in 'abc' if c!=X_]; W=(['','ab','ac'],['b','bc'],['c','cb'])[n-2]
        equal(('G',''),x,per(W,lambda a,b:lin((8,t10[d]),(-40,word(d,mir(a)+Y_+Z_+b)),(-40,word(d,mir(a)+Z_+Y_+b)))),'trace '+X_)
    if n==5:
        o=lin((-4,babc(d)),(-4,babc(e)),(-4,X[d])); equal(('G',''),x,[[lin((sum(d)-1,q[d]),(-8,bacb(d))),o],[o,lin((sum(d)-1,q[e]),(-8,bacb(e)))]],'neighbours')
print('short forms equal to the stored rows:',dict(c2))
print('words of length at most six in the model:',len({n[3] for n in ids if isinstance(n,tuple) and n[:2]==('four','word')}),'names',len([1 for n in ids if isinstance(n,tuple) and n[:2]==('four','word')]))
