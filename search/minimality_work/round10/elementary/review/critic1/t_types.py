"""Rows that belong to one pair type: every row is compared with the average (weight 1/540 inside a context, 1/600 between two contexts) of a number or a
Gram matrix that I write down for ONE ordered triple (order, i, j).  Lines: d19 43,48,51,52; coupled 96,108,110,112,114; curvature 46,47,49,62."""
from own import *
from fractions import Fraction as Fr
def capf(d):
    """my own copy of the table of caps for 10 p (facts, section 6)"""
    a,b=sorted(d); T={(2,2):(25,27),(2,3):(40,39),(2,4):(28,27),(2,5):(40,39),(2,6):(25,27),(2,7):(20,27),(2,8):(14,27),(3,5):(200,189),(3,6):(25,27),(3,7):(2,3),(4,5):(40,39),(4,6):(50,69),(5,5):(20,27),(1,9):(80,297)}
    return Fr(2,5) if a==1 and b<=8 else Fr(*T.get((a,b),(10,9)))
def triples(o):
    """(kind, type, i, j, X, Y, Z): kind 0 = both in X, 1 = i in X, j in Y"""
    for X,Y,Z in permutations(range(3)):
        for i in range(10*X,10*X+10):
            for kind,W in ((0,X),(1,Y)):
                for j in range(10*W,10*W+10):
                    if j==i: continue
                    cnt=[]
                    for c in (X,Y,Z):
                        t=[0,0,0]
                        for y in range(10*c,10*c+10):
                            if y in (i,j): continue
                            k=int(o.a[i,y])+2*int(o.a[j,y])
                            if k: t[k-1]+=1
                        cnt.append(tuple(t))
                    yield kind,((0,kind),((0,1),) if o.a[i,j] else (),tuple(cnt)),i,j,X,Y,Z
def parse(s):
    """the type of a stored row"""
    a,b=s.index('colours='),s.index(' edges='); c=s.index(' counts='); return (eval(s[a+8:b]),eval(s[b+7:c]),eval(s[c+8:]))
def run(n,M,R,seed=0,mut=None,cfg=None):
    cfg=cfg or cfg_of(COV[n],seed); x=M.x(cfg); o=O(cfg); G=o.G; F=o.F; t=o.t; PG=[np.array([[o.ip(a,P@b) for b in o.g] for a in o.g]) for P in o.P]; PPG={(a,b):np.array([[o.ip(o.P[a]@g1,o.P[b]@g2) for g2 in o.g] for g1 in o.g]) for a in range(3) for b in range(3) if a!=b}
    H=np.array([[o.ip(o.S@a,o.S@b) for b in o.g] for a in o.g]); acc=defaultdict(lambda:defaultdict(lambda:0.0)); K9=9 if mut!='path' else 10
    for kind,ty,i,j,X,Y,Z in triples(o):
        w=1/540 if kind==0 else 1/600; A=acc[ty]; d=(ty[2][1][0]+ty[2][1][2]+(kind==1 and bool(ty[1])),ty[2][2][0]+ty[2][2][2]); e=(ty[2][1][1]+ty[2][1][2],ty[2][2][1]+ty[2][2][2]) if kind==0 else (ty[2][0][1]+ty[2][0][2]+bool(ty[1]),ty[2][2][1]+ty[2][2][2])
        assert d==o.d(i,Y,Z) and e==(o.d(j,Y,Z) if kind==0 else o.d(j,X,Z)); c,cc=float(capf(d)),float(capf(e)); ti,tj=t[i],t[j]; g2=abs(G[i,j])**2; A['d']=d; A['e']=e
        if kind==1 and ty[1]:
            A['43a']+=w*(c-ti)*g2; A['43b']+=w*(c-ti)*tj; A['51']+=w*(c-ti)*(cc-tj)
            if d[0]==2 and 2<=d[1]<=5: kap={2:Fr(7,48),3:Fr(27,169),4:Fr(11,75),5:Fr(20,169)}[d[1]]; A['48']+=w*g2*(c-ti-float(kap)*(10/9-tj))
            v=np.array([G[j,i],np.sqrt(ti*tj)]); A['52']=A['52']+w*np.real(np.outer(v.conj(),v))
            continue
        if ty[1]: continue
        be=[PG[Y][j,i],PG[Z][j,i]] if kind==0 else [PG[Z][j,i]]
        A['96a']+=w*(c-ti)*(cc-tj); A['96b']+=w*(c-ti)*tj; A['96c']+=w*(cc-tj)*ti; v=np.array([np.sqrt(ti*tj)]+be); A['108']=A['108']+w*np.real(np.outer(v.conj(),v)); A['112']+=w*(1-4*abs(be[0])**2)
        if kind==0:
            A['114']+=w*(1-4*abs(be[1])**2); h=H[j,i]; p=o.p; A['46']+=w*100*((1-9*p[i])*(1-9*p[j])-abs(h)**2); r=np.sqrt(ti*tj); A['47']=A['47']+w*np.array([[10*ti*(1-9*p[j]),10*r*np.real(h)],[10*r*np.real(h),10*tj*(1-9*p[i])]])
            for nm,(b1,c1) in dict(h=(Y,Z),k=(Z,Y)).items(): A['49'+nm]+=w*(16-90*(p[i]+p[j])+540*np.real(o.ip(o.P[b1]@o.f[i],o.P[c1]@o.f[j]))) if mut!='49' else w*(16-90*(p[i]+p[j])-540*np.real(o.ip(o.P[b1]@o.f[i],o.P[c1]@o.f[j])))
            v=np.array([r]+be+[h]); A['62']=A['62']+10*w*np.real(np.outer(v.conj(),v))
    cd=lambda d:(capf(d).numerator,capf(d).denominator)
    def per(kind,line):
        g=defaultdict(list)
        for row in M.rows(kind,line): g[parse(row.loc['p'])].append(row)
        return g
    nm=lambda ty:(n,ty)
    for ty,rows in per('I','d19.py:apply:43').items():
        assert len(rows)==2; A=acc.get(ty); a,b=cd(tuple(rows[0].loc['d']))
        for k,row in zip(('43a','43b'),rows): R.add('d19:43',b*A[k] if A else 0,M.value(row,x),b,nm(ty))
    for ty,rows in per('I','d19.py:apply:48').items():
        row,=rows; d=tuple(row.loc['d']); a,b=cd(d); l={2:48,3:169,4:75,5:169}[d[1]]; A=acc.get(ty); R.add('d19:48',9*l*b*A['48'] if A else 0,M.value(row,x),9*l*b,nm(ty))
    for ty,rows in per('I','d19.py:apply:51').items():
        row,=rows; A=acc.get(ty); d,h=tuple(row.loc['d']),tuple(row.loc['h']); R.add('d19:51',cd(d)[1]*cd(h)[1]*A['51'] if A else 0,M.value(row,x),cd(d)[1]*cd(h)[1],nm(ty))
    for ty,rows in per('G','d19.py:apply:52').items():
        row,=rows; A=acc.get(ty); R.add('d19:52',A['52'] if A else np.zeros((2,2)),M.value(row,x),1,nm(ty))
    for ty,rows in per('I','coupled.py:apply:96').items():
        assert len(rows)==3; A=acc.get(ty); d,e=tuple(rows[0].loc['d']),tuple(rows[0].loc['e']); b,h=cd(d)[1],cd(e)[1]
        for k,f,row in zip(('96a','96b','96c'),(b*h,b,h),rows): R.add('coupled:96',f*A[k] if A else 0,M.value(row,x),f,nm(ty))
    for ty,rows in per('G','coupled.py:apply:108').items():
        row,=rows; A=acc.get(ty); s=[0]+[k+1 for k,z in enumerate(ty[2][1:] if ty[0][1]==0 else ty[2][2:]) if z[2]]; R.add('coupled:108',A['108'][np.ix_(s,s)] if A else np.zeros((len(s),)*2),M.value(row,x),1,nm(ty)); full=A['108'] if A else None
        if A is not None: rest=[k for k in range(len(full)) if k not in s]; assert not rest or abs(full[rest]).max()<1e-12
    for ty,rows in per('I','coupled.py:apply:110').items():
        row,=rows; A=acc.get(ty); R.add('coupled:110',A['108'][0,0] if A else 0,M.value(row,x),1,nm(ty)); assert A is None or abs(A['108']).sum()-A['108'][0,0]<1e-12
    for l in ('112','114'):
        for ty,rows in per('I','coupled.py:apply:'+l).items():
            row,=rows; A=acc.get(ty); R.add('coupled:'+l,A[l] if A else 0,M.value(row,x),1,nm(ty))
    for ty,rows in per('I','curvature.py:apply:46').items(): row,=rows; A=acc.get(ty); R.add('curvature:46',A['46'] if A else 0,M.value(row,x),100,nm(ty))
    for ty,rows in per('G','curvature.py:apply:47').items(): row,=rows; A=acc.get(ty); R.add('curvature:47',A['47'] if A else np.zeros((2,2)),M.value(row,x),10,nm(ty))
    for ty,rows in per('I','curvature.py:apply:49').items():
        assert len(rows)==2; A=acc.get(ty)
        for k,row in zip('hk',rows): R.add('curvature:49',A['49'+k] if A else 0,M.value(row,x),16,nm(ty))
    for ty,rows in per('G','curvature.py:apply:62').items():
        row,=rows; A=acc.get(ty); s=[0]+[k+1 for k,z in enumerate(ty[2][1:]) if z[2]]+[3]; R.add('curvature:62',A['62'][np.ix_(s,s)] if A else np.zeros((len(s),)*2),M.value(row,x),10,nm(ty))
    return acc
if __name__=='__main__':
    M=Model(); R=Report(); T=set()
    for n in [int(v) for v in sys.argv[1:]] or [3,1,27]: T|=set(run(n,M,R,n))
    print('oriented types met',len(T)); R.show()
    Q=Report(); run(3,M,Q,0,'49'); print('mutation: sign of the path term in 49'); print({k:v for k,v in Q.r.items() if '49' in k})
