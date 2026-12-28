"""Exact integer check of a certificate for the elementary model (elem.py) on a list of pair types. Only integers, and only the rows of the model:
0. the frequencies of the pair types lie between 0 and 1, and the types outside the list have frequency 0;
1. vanish(): zeros propagate (a sum of nonnegative terms that is <= 0 vanishes, and so does a Gram entry next to a zero diagonal);
   exclude(): a weighted sum of rows that contain only frequencies shows that further pair types have frequency 0 (optional part 'counting');
2. interval(): bounds for all other variables follow from the rows (interval arithmetic, |x_ij|^2 <= x_ii x_jj for Gram entries), rounded outwards;
3. the weighted sum of the rows is constant + leftover, and the intervals bound the leftover.
Rows of the lines in UNCHECKED are never used; every other row must come from a line that is proved (lines.txt). Soundness: exclusions/14-ten-ten-ten/checker.md."""
import sys,os; from math import isqrt; from collections import Counter,defaultdict
__debug__ or sys.exit('run without -O: the checks are assert statements')
import elem; from elem import line
UNCHECKED={'coupled.py:apply:%d'%i for i in range(158,164)}|{'pencil.py:pencil:19','pencil.py:pencil:21','pencil.py:spectral:41','pencil.py:spectral:42','pencil.py:spectral:50','fastcancel.py:apply:58','coupled.py:D:159'}
PROVED={(k,l):p for k,l,_,_,_,p in (r.split() for r in open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'lines.txt')) if r[0]!='#')}; assert len(PROVED)==145 and not UNCHECKED&{l for k,l in PROVED}
ONE=1<<44
def allowed(kind,tag):
    """may the row be used? kind E, I, G"""
    l=line(tag)
    if l in UNCHECKED: return False
    assert (kind,l) in PROVED,('no proof listed',kind,l); return True
def classes(): return sorted((a,b) for a in range(1,10) for b in range(1,10) if a+b<=10 and max(a,b)>1)
def model(dim,case=''): return elem.problem(classes(),dim,case)
def frequencies(s):
    """variable of the frequency of every pair type"""
    rep={}
    for k,p in s.pairs.items():
        if p.r: (r,)=p.r; assert p.r[r]==1; rep[k]=r
    return rep
def conditions(s):
    """(kind, terms, pair of diagonals): 0 equation, 1 nonnegative sum, 2 off-diagonal Gram entry"""
    cons=[]
    def cl(f): assert all(type(c) is int for c in f.values()); return {j:c for j,c in f.items() if c}
    for i,f in enumerate(s.eq):
        if allowed('E',s.eq.tags[i]): cons.append((0,cl(f),None)); assert PROVED['E',line(s.eq.tags[i])]!='empty' or not cons[-1][1]
    for i,f in enumerate(s.pos):
        if allowed('I',s.pos.tags[i]): cons.append((1,cl(f),None))
    for b,M in enumerate(s.blocks):
        if not allowed('G',s.blocks.tags[b]): continue
        o=len(cons); cons+=[(1,cl(M[a][a]),None) for a in range(len(M))]
        for a in range(len(M)):
            for c in range(a):
                f=cl(M[a][c])
                if f: cons.append((2,f,(o+a,o+c)))
    return cons
def vanish(s,cons,keep):
    rep=frequencies(s); zero=set(rep.values())-set(keep); edge={tuple(sorted((p.degree(0),p.degree(1)))):rep[k] for k,p in s.pairs.items() if k in rep and p.edges}
    zero|={i for k,i in s.ids.items() if k[:2]==('four','edge_comm') and edge[tuple(sorted(k[2:4]))] not in keep}   # averages over the edges between two degree classes
    nn={0}|{j for k,f,_ in cons if k==1 and len(f)==1 for j,c in f.items() if c>0}; at=defaultdict(list); near=defaultdict(list)
    for i,(k,f,d) in enumerate(cons):
        for j in f: at[j].append(i)
        for x in d or (): near[x].append(i)
    todo=list(range(len(cons))); on=[True]*len(cons)
    def push(L):
        for x in L:
            if not on[x]: on[x]=True; todo.append(x)
    while todo:
        i=todo.pop(); on[i]=False; k,f,d=cons[i]; g={j:c for j,c in f.items() if j not in zero}
        if not g:
            if k==1: push(near[i])
            continue
        if k==2 and all(any(j not in zero for j in cons[x][1]) for x in d): continue
        same=all(j in nn for j in g) and (max(g.values())<0 or k!=1 and min(g.values())>0)
        if same or k!=1 and len(g)==1:
            assert 0 not in g,'the list is impossible already by counting'
            for j in g: zero.add(j); push(at[j])
    return zero
def interval(cons,zero,freq,rounds=14):
    """integers lo,hi with lo <= ONE*x <= hi for every variable that does not vanish"""
    lo,hi={0:ONE},{0:ONE}
    for r in freq: lo[r]=0; hi[r]=ONE
    L=[(k,[(j,c) for j,c in f.items() if j not in zero],d) for k,f,d in cons]
    def top(f):
        """finite part of the upper bound of the sum and the number of unbounded terms"""
        t=n=0
        for j,c in f:
            b=(hi if c>0 else lo).get(j)
            if b is None: n+=1
            else: t+=c*b
        return t,n
    def tighten(f,low,sign):
        """sign*sum >= -low"""
        f=f if sign>0 else [(j,-c) for j,c in f]; t,n=top(f); t+=low; ch=0
        if n>1: return 0
        for j,c in f:
            b=(hi if c>0 else lo).get(j)
            if n and b is not None: continue
            rest=t if b is None else t-c*b          # the other terms sum to at most rest: c x >= -rest
            if c>0:
                v=-(rest//c)-1
                if j not in lo or v>lo[j]+(abs(lo[j])>>7): ch+=1
                if j not in lo or v>lo[j]: lo[j]=v
            else:
                v=rest//(-c)+1
                if j not in hi or v<hi[j]-(abs(hi[j])>>7): ch+=1
                if j not in hi or v<hi[j]: hi[j]=v
        return ch
    for it in range(rounds):
        ch=0
        for k,f,d in L:
            if not f: continue
            if k==2:
                (a,n),(b,m)=top(L[d[0]][1]),top(L[d[1]][1])
                if n or m: continue
                w=isqrt(max(a,0)*max(b,0))+1; ch+=tighten(f,w,1)+tighten(f,w,-1)
            else: ch+=tighten(f,0,1)+(tighten(f,0,-1) if k==0 else 0)
        if ch<200: break
    return lo,hi
def exclude(s,cons,zero,cert):
    """frequencies that vanish by counting: the weighted sum of the rows is >= 0 and has only negative multiples of nonnegative variables"""
    res=Counter(); nn=set(frequencies(s).values())|{j for k,f,_ in cons if k==1 and len(f)==1 for j,c in f.items() if c>0}
    for n,rows in (('equalities',s.eq),('nonnegative',s.pos)):
        for i,y in cert[n].items():
            assert type(y) is int and (n=='equalities' or y>=0) and allowed('E' if n=='equalities' else 'I',rows.tags[int(i)])
            for j,c in rows[int(i)].items(): res[j]+=c*y
    out={j for j,v in res.items() if v and j not in zero}; assert 0 not in out and all(res[j]<0 and j in nn for j in out); return out
def check(s,cert,keep):
    cons=conditions(s); zero=vanish(s,cons,keep)
    if 'counting' in cert: zero=vanish(s,cons,set(keep)-exclude(s,cons,zero,cert['counting']))
    lo,hi=interval(cons,zero,set(frequencies(s).values())-zero); res=Counter(); assert s.one=={0:1}
    for n,rows in (('equalities',s.eq),('nonnegative',s.pos)):
        for i,y in cert[n].items():
            assert type(y) is int and (n=='equalities' or y>=0) and allowed('E' if n=='equalities' else 'I',rows.tags[int(i)])
            for j,c in rows[int(i)].items(): res[j]+=c*y
    for i,L in cert['factors'].items():
        b=s.blocks[int(i)]; assert allowed('G',s.blocks.tags[int(i)]) and len(L)==len(b)
        for a,row in enumerate(L):
            assert len(row)==a+1 and all(type(x) is int for x in row)
            for c in range(a+1):
                f=b[a][c]; assert f==b[c][a]
                if f:
                    dot=sum(x*y for x,y in zip(row,L[c]))*(1 if a==c else 2)
                    for j,v in f.items(): res[j]+=v*dot
    c=res.pop(0,0); e=sum(max(v*lo[j],v*hi[j]) for j,v in res.items() if v and j not in zero); return c*ONE,e,len(zero)
if __name__=='__main__':
    import json,gzip; dim,cert,keep=sys.argv[1:4]; s=model(bool(int(dim))); K={int(x) for x in open(keep).read().split()}; c,e,z=check(s,json.loads(gzip.decompress(open(cert,'rb').read())),K); assert c+e<0; print(len(s.ids),'variables (',z,'vanish)',len(s.blocks),'blocks',len(K),'pair types'); print(f'0 <= weighted sum <= {c} + {e} < 0')
