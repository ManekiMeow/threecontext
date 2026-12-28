"""Mutation tests: changed certificates given to the official checkE.check on the stored rows.  vanish() and interval() do not depend on the main part of the certificate; their results are
taken from the unchanged official run (official.py), and recomputed when the counting part changes.   usage: mutate.py CASE"""
import sys,pickle,copy,random,time,gc,resource; import official as O, wsum as W
C=O.checkE; case=sys.argv[1]; t=time.time(); s=O.model(case); K=O.verify.keep(s,case); cert=W.certificate(case); save=pickle.load(open(W.HERE+f'official_{case}.pkl','rb')); cons=C.conditions(s); gc.collect(); gc.freeze(); R=random.Random(5)
real=(C.vanish,C.interval,C.conditions); state=dict(exact=False); first=None
def vanish(s_,c_,keep):
    global first
    if state['exact']: return real[0](s_,c_,keep)
    if 'counting' in cert and set(keep)==K:               # first stage, before the counting part
        if first is None: first=pickle.load(open(W.HERE+'zero_first.pkl','rb')) if case=='leaf' and __import__('os').path.exists(W.HERE+'zero_first.pkl') else real[0](s_,c_,keep); pickle.dump(first,open(W.HERE+'zero_first.pkl','wb')) if case=='leaf' else None
        return first
    return save['zero']
C.conditions=lambda s_:cons; C.vanish=vanish; C.interval=lambda *a:real[1](*a) if state['exact'] else save['lohi']
base=None; n=0; summary=[]
def show(name,c2,expect,exact=False):
    """expect: 'refuse' = must raise; 'no' = must not give a contradiction; 'pass' = must pass; '?' = report only (sound in any case)"""
    global n; n+=1; state['exact']=exact
    try: c,e,z=C.check(s,c2,K); r='accepted' if c<0 and c+e<0 else 'no conclusion'; txt='(c+e)/|c0| = %.4g'%((c+e)/base if base else (c+e)/-c)
    except Exception as x: r='refused'; txt=type(x).__name__+(': '+str(x)[:60] if str(x) else '')
    ok={'refuse':r=='refused','no':r!='accepted','pass':r=='accepted','?':True}[expect]; summary.append((name,r,ok)); print('%-3d %-78s %-14s %s%s'%(n,name,r,txt,'' if ok else '   <<<<< UNEXPECTED'),flush=True); state['exact']=False
def cp(**k): d=dict(cert); d.update(k); return d
def mod(part,i,y): d=dict(cert[part]); d[i]=y; return cp(**{part:d})
c,e,z=C.check(s,cert,K); base=-c; print(case,'unchanged: c',c,'e',e,'ratio',(c+e)/-c,'%.0fs'%(time.time()-t),flush=True)
E_,I_,G_=(cert[k] for k in ('equalities','nonnegative','factors')); tagged=lambda T,l:[i for i,x in enumerate(T.tags) if O.elem.line(x)==l]; big=lambda D:max(D,key=lambda i:abs(D[i]))
# --- must be refused
show('inequality with the largest weight: negative multiplier',mod('nonnegative',big(I_),-I_[big(I_)]),'refuse')
j=R.choice(list(I_)); show('another inequality: multiplier -1',mod('nonnegative',j,-1),'refuse')
show('multiplier of an inequality as float',mod('nonnegative',j,float(I_[j])),'refuse'); show('multiplier of an equation as float',mod('equalities',next(iter(E_)),1.0),'refuse'); show('multiplier True',mod('nonnegative',j,True),'refuse'); show('multiplier as string',mod('equalities',next(iter(E_)),'5'),'refuse')
for l in ('coupled.py:D:159','coupled.py:apply:158','coupled.py:apply:163','fastcancel.py:apply:58'):
    L=tagged(s.pos,l); show('refused inequality %s, row %d, multiplier 1 (%d rows)'%(l,L[0],len(L)),mod('nonnegative',str(L[0]),1),'refuse'); show('   the same row addressed by a negative index',mod('nonnegative',str(L[-1]-len(s.pos)),1),'refuse')
for l in ('pencil.py:pencil:19','pencil.py:pencil:21'):
    L=tagged(s.blocks,l); z=len(s.blocks[L[0]]); show('refused block %s, number %d, unit matrix of size %d'%(l,L[0],z),mod('factors',str(L[0]),[[0]*a+[1] for a in range(z)]),'refuse')
show('row number = number of inequalities',mod('nonnegative',str(len(s.pos)),1),'refuse'); show('row number = number of equations',mod('equalities',str(len(s.eq)),1),'refuse'); show('row number "1.5"',mod('equalities','1.5',1),'refuse')
if case=='noleaf': show('the inequality "some event is a leaf" (row 147774) in the case without leaves',mod('nonnegative','147774',10**30),'refuse')
g=max(G_,key=lambda i:len(G_[i])); L=G_[g]; show('factor (size %d) without its last row'%len(L),mod('factors',g,L[:-1]),'refuse'); show('factor with an additional row',mod('factors',g,L+[[0]*(len(L)+1)]),'refuse'); show('factor as full square matrix',mod('factors',g,[r+[0]*(len(L)-len(r)) for r in L]),'refuse'); show('factor with a float entry',mod('factors',g,[[float(L[0][0])]]+L[1:]),'refuse')
h=next(i for i in G_ if len(G_[i])!=len(L)); show('factor moved to a block of another size',mod('factors',h,L),'refuse')
# --- wrong but well formed: must not give a contradiction, unless the weighted sum is a valid contradiction anyway
srt=sorted(E_,key=lambda i:-abs(E_[i]))
for q in (0,10,100,1000,len(srt)//2): i=srt[q]; show('equation %s (rank %d by weight): changed sign'%(i,q),mod('equalities',i,-E_[i]),'?')
srt=sorted(I_,key=lambda i:-I_[i])
for q in (0,10,100,1000): i=srt[q]; show('inequality %s (rank %d by weight): weight doubled'%(i,q),mod('nonnegative',i,2*I_[i]),'?')
i=srt[0]; d=dict(I_); y=d.pop(i); k=next(str(a) for a in range(int(i)+1,len(s.pos)) if str(a) not in d and O.elem.line(s.pos.tags[a]) not in C.UNCHECKED); d[k]=y; show('heaviest inequality %s moved to the row %s'%(i,k),cp(nonnegative=d),'?')
show('all inequalities removed',cp(nonnegative={}),'no'); show('all equations removed',cp(equalities={}),'no'); show('all factors removed',cp(factors={}),'no'); show('empty certificate',cp(equalities={},nonnegative={},factors={}),'no')
Z=save['zero']; alive=lambda b,a:any(j not in Z for j in s.blocks[int(b)][a][a]); top={}
for i,M in G_.items():                                     # heaviest block of every (size, line) whose first diagonal entry does not vanish
    if len(M)>=3 and alive(i,0): k=(len(M),O.elem.line(s.blocks.tags[int(i)])); top[k]=max(top.get(k,i),i,key=lambda b:abs(G_[b][0][0]))
z=next(z for z in sorted({k[0] for k in top}) if sum(k[0]==z for k in top)>1); u,v=[top[k] for k in sorted(top) if k[0]==z][:2]
d=dict(G_); d[u],d[v]=d[v],d[u]; show('factors of the blocks %s (%s) and %s (%s), both of size %d, exchanged'%(u,O.elem.line(s.blocks.tags[int(u)]),v,O.elem.line(s.blocks.tags[int(v)]),z),cp(factors=d),'?')
d=dict(G_); d[g]=[[-x for x in r] for r in L]; show('one factor with all signs changed (same matrix L L^T)',cp(factors=d),'pass')
d={i:[[x+R.choice((-1,1)) for x in r] for r in M] for i,M in G_.items()}; show('every entry of every factor changed by +-1',cp(factors=d),'?')
i=max((i for i in G_ if alive(i,0)),key=lambda i:abs(G_[i][0][0])); M=[r[:] for r in G_[i]]; M[0][0]=2*M[0][0]; d=dict(G_); d[i]=M; show('largest live entry [0][0] of a factor (block %s) doubled'%i,cp(factors=d),'?')
M=[r[:] for r in G_[i]]; M[1][0]=-M[1][0]; d=dict(G_); d[i]=M; show('sign of the entry [1][0] of the same factor changed',cp(factors=d),'?')
show('everything multiplied by 3 (rows by 9)',cp(equalities={i:9*y for i,y in E_.items()},nonnegative={i:9*y for i,y in I_.items()},factors={i:[[3*x for x in r] for r in M] for i,M in G_.items()}),'pass')
# --- unusual but harmless input
i=next(iter(I_)); d=dict(I_); y=d.pop(i); d['0'+i]=y; show('row number with a leading zero (the same row)',cp(nonnegative=d),'pass')
if case=='leaf': d=dict(I_); y=d.pop(str(len(s.pos)-1)); d['-1']=y; show('last inequality addressed as -1 (the same row)',cp(nonnegative=d),'pass')
show('unknown additional section',cp(foo={'1':1}),'pass')
if case=='leaf':
    k=cert['counting']; q=lambda **a:cp(counting={**k,**a}); a=dict(k['nonnegative']); f=next(iter(a))
    show('counting: negative multiplier of an inequality',q(nonnegative={**a,f:-a[f]}),'refuse'); show('counting: refused row',q(nonnegative={**a,str(tagged(s.pos,'fastcancel.py:apply:58')[0]):1}),'refuse'); b=dict(k['equalities']); f=next(iter(b)); show('counting: sign of an equation changed',q(equalities={**b,f:-b[f]}),'refuse'); b.pop(f); show('counting: one equation missing',q(equalities=b),'refuse'); show('counting: one inequality missing',q(nonnegative={f:a[f] for f in list(a)[1:]}),'refuse')
print('tests',n,'unexpected',[x for x in summary if not x[2]],'%.0fs'%(time.time()-t),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB')
