"""Second, independent exact verification of ../cert_noleaf.json.gz and ../cert_leaf.json.gz (exclusions/14-ten-ten-ten/checker.md, section 2).
usage: rows.py [DIR]   once, then   verify2.py [DIR]     must end with "all confirmed"; about one minute
Input: the rows and the names of the variables written by rows.py, the certificates, ../lines.txt.  No code of the model or of checkE.py is imported.
For a realization let x be the vector of averages, x_0=1.  The certificate gives  0 <= c + sum_j v_j x_j  with integers c, v_j.
Here the sum over j != 0 is bounded without any further row:
  * x_j is an average over an event S_j (pair types or degree classes); it vanishes if no type of S_j can occur (pairtypes.occurs, proved by hand);
  * lo_j P(S_j) <= x_j <= hi_j P(S_j) with the constants of apriori.bound (|<u,v>| <= |u||v|, p <= 1/9);
  * the frequencies of all pair types with both events in one context add up to 1, and so do those with the events in two contexts.
So  sum_j v_j x_j <= (terms without event) + max_t C_t + max_t C'_t,  C_t = sum over the variables whose event contains the type t of max(v_j lo_j, v_j hi_j).
All numbers are integers or fractions.Fraction."""
import sys,os,json,collections,time,random,resource
from fractions import Fraction as F
__debug__ or sys.exit('run without -O: the checks are assert statements')
import wsum as W, pairtypes as T, apriori as A
# a row may be used only if its program line is proved, i.e. listed in ../lines.txt (kind, line, numbers, part of the proof)
PROVED={(k,l):p for k,l,_,_,_,p in (r.split() for r in open(W.HERE+'../lines.txt') if r[0]!='#')}; assert len(PROVED)==145
def selftest(m,cert,res,primes=(2**61-1,2**31-1)):
    """evaluate both sides at a random integer vector modulo a prime: sum_j res_j x_j = sum y_i (row_i,x) + sum_b sum_k L_b[:,k]^T G_b(x) L_b[:,k]"""
    for p in primes:
        rnd=random.Random(p); x=[rnd.randrange(p) for _ in range(int(m['nv']))]; left=sum(v*x[j] for j,v in res.items())%p; right=0
        for name,k in (('equalities','E'),('nonnegative','I')):
            P,J,V=m[k+'_p'],m[k+'_j'],m[k+'_v']
            for i,y in cert[name].items(): a,b=int(P[int(i)]),int(P[int(i)+1]); right+=y*sum(v*x[j] for j,v in zip(J[a:b].tolist(),V[a:b].tolist()))
        P,J,V,S,N=m['G_p'],m['G_j'],m['G_v'],m['G_first'],m['G_size']
        for i,L in cert['factors'].items():
            i=int(i); n=int(N[i]); g=[[0]*n for _ in range(n)]; h=int(S[i])
            for a in range(n):
                for b in range(a+1): s,t=int(P[h]),int(P[h+1]); h+=1; g[a][b]=g[b][a]=sum(v*x[j] for j,v in zip(J[s:t].tolist(),V[s:t].tolist()))%p if s<t else 0
            for k in range(n):
                col=[L[a][k]%p if k<=a else 0 for a in range(n)]; right+=sum(col[a]*sum(u*w for u,w in zip(g[a],col))%p for a in range(k,n) if col[a])
        assert (left-right)%p==0; print('   self-test of the weighted sum modulo',p,'passed',flush=True)
def bound(res,ids,case,verbose=True):
    """exact upper bound of sum_{j != 0} res_j x_j"""
    inv={j:q for q,j in ids.items()}; f,where=T.frequencies(ids); allnames=list(where); cl=A.Classes(allnames); can={k for k in allnames if T.occurs(k,case)}; size={j:len(T.images(k)) for j,k in f.items()}
    assert all(k in where for k in T.all_types() if T.occurs(k,case))                    # every type that can occur has a variable
    per=({},{}); free=F(0); kinds=collections.Counter(); part=collections.defaultdict(F); alive=0
    for j,v in res.items():
        if j==0: continue
        q=inv[j]; s=cl(q)
        if A.vanishes(q): kinds['no triangle']+=1; continue
        lo,hi=A.bound(q); assert lo<=0<=hi or q[1:]==('r',); x=v*hi if v>0 else v*lo
        if s is None: free+=x; part['no event']+=x; alive+=1; continue
        dest,S=s
        if isinstance(S,tuple):
            _,Aa,Bb,d=S
            if not (Aa&can and Bb&can): kinds['empty class']+=1; continue
            S=cl.root[d]
        S=S&can
        if not S: kinds['empty class']+=1; continue
        alive+=1
        if q[1:]==('r',): x=F(v)                                                        # the frequency itself: exact
        if x:
            for o,n in collections.Counter(where[k] for k in S).items(): per[dest][o]=per[dest].get(o,F(0))+x*F(n,size[o])
    top=[max(D.values(),default=F(0)) for D in per]; arg=[max(D,key=D.get,default=None) for D in per]; total=free+sum(max(F(0),t) for t in top)
    return total,dict(alive=alive,vanish=dict(kinds),names=len(can),types=len({where[k] for k in can}),free=free,top=top,arg=[f.get(a) for a in arg])
def run(case,m,lines,cert,test=True):
    t=time.time(); ids=T.load(); nI=len(m['I_line']); last=nI-1
    # the last inequality is the only one of its line: "some event is a leaf"; it is not available in the case without leaves
    L=lines['I'][m['I_line'][last]]; assert L=='elem.py:problem:110' and int((m['I_line']==m['I_line'][last]).sum())==1; a,b=int(m['I_p'][last]),int(m['I_p'][last+1]); form=dict(zip(m['I_j'][a:b].tolist(),m['I_v'][a:b].tolist())); f,where=T.frequencies(ids)
    want=collections.Counter(where[k] for k in where if k[0]==(0,0) and T.leaf(T.degrees(k)[0])); assert form=={0:-1,**{j:30*n for j,n in want.items()}}
    good={k:[(k,l) in PROVED and (case=='leaf' or l!='elem.py:problem:110') for l in lines[k]] for k in 'EIG'}; allow=lambda k,i:good[k][m[k+'_line'][i]]
    print(case,': rows used',{n:len(cert[n]) for n in ('equalities','nonnegative','factors')},flush=True); used=collections.Counter()
    for n,k in (('equalities','E'),('nonnegative','I'),('factors','G')):
        for i in cert[n]: used[k,lines[k][m[k+'_line'][int(i)]]]+=1
    assert all(q in PROVED for q in used); print('   program lines used',len(used),', all proved; per part',dict(collections.Counter(PROVED[q] for q in used)))
    res=W.wsum(m,cert,allow); c=res.pop(0,0); print('   constant',c,'%.0fs'%(time.time()-t),flush=True)
    if test: selftest(m,cert,{0:c,**res})
    e,info=bound(res,ids,case); print('   pair types that can occur',info['types'],'(names',info['names'],'); variables with a coefficient',len(res),'of these alive',info['alive'],'vanish by definition',info['vanish'])
    up=lambda x:-((-x.numerator)//x.denominator)
    print('   leftover <=',up(e),'= %.6f of |constant|: without event %.6f, same context %.6f, two contexts %.6f'%tuple(float(x/-c) for x in (e,info['free'],*info['top'])))
    print('   largest types',info['arg']); ok=c<0 and c+e<0; print('   0 <= weighted sum <=',c+up(e),'< 0 : contradiction, no realization' if ok else 'NOT NEGATIVE: no conclusion','%.0fs'%(time.time()-t),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB',flush=True); return ok,c,e
if __name__=='__main__':
    if len(sys.argv)>1: W.DATA[0]=os.path.join(sys.argv[1],'')
    m,lines=W.load(); r=[run(case,m,lines,W.certificate(case))[0] for case in ('noleaf','leaf')]; print('all confirmed' if all(r) else 'FAILED'); sys.exit(0 if all(r) else 1)
