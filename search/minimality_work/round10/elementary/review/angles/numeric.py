"""Compare every row of part "angles" with its explicit witness on formal configurations.
usage: numeric.py SECONDS OUT.pkl spec...     spec = stored:graphs.txt:0-50 | seeds:0-10[:leaf|:noleaf] | file:/path/to/own_graphs.pkl:0-50
The row of the model is evaluated with the variables of evalmodel.py (M.x); the witness with witness.py."""
import sys,time,pickle; T0=time.time(); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); HERE='/tmp/claude-0/s/787916103361/scratchpad/review/angles'; sys.path.insert(0,HERE)
from bench import *
from witness import Direct,cap10,cls
from fractions import Fraction
LINES=[('E','coupled.py:apply:115'),('E','coupled.py:apply:117'),('E','coupled.py:apply:133'),('E','coupled.py:apply:135'),('G','coupled.py:apply:57'),('G','coupled.py:apply:108'),('G','coupled.py:apply:143'),('G','coupled.py:apply:145'),
('I','coupled.py:apply:65'),('I','coupled.py:apply:96'),('I','coupled.py:apply:110'),('I','coupled.py:apply:112'),('I','coupled.py:apply:114'),('I','coupled.py:Q:159'),
('E','pencil.py:apply:102'),('G','pencil.py:apply:90'),('G','pencil.py:apply:91'),('G','pencil.py:apply:94'),('I','fastcancel.py:apply:55'),
('E','adjacent_mass.py:apply:38'),('G','adjacent_mass.py:apply:61'),('I','adjacent_mass.py:apply:62'),('I','adjacent_mass.py:apply:72'),('I','adjacent_mass.py:apply:76'),('I','adjacent_mass.py:apply:78')]

def ptype(txt):
    """degrees and common counts of the pair string stored in loc, from the counts only"""
    import re
    m=re.match(r'pair colours=(.*) edges=(.*) counts=(.*)$',txt); c,e,n=[eval(z) for z in m.groups()]; edge=bool(e); dest=c[1]
    if dest==0: d=(n[1][0]+n[1][2],n[2][0]+n[2][2]); h=(n[1][1]+n[1][2],n[2][1]+n[2][2]); com=(n[1][2],n[2][2])
    else: d=(n[1][0]+edge,n[2][0]+n[2][2]); h=(n[0][1]+edge,n[2][1]+n[2][2]); com=(n[2][2],)
    return dest,edge,d,h,com

def witness(line,k,row,D,order):
    """value of the row from the definitions; order = position of the row among the rows with the same local variables"""
    l=row.loc; W=lambda *v:np.array(v,float); O=lambda v:np.outer(v,v); E=D.E
    one=lambda R:1.0
    if line=='coupled.py:apply:57': return E(l['d'],lambda R:O(W(1,R['t'],R['qB'],R['qC'])))
    if line=='coupled.py:apply:65': return E(l['d'],[lambda R:R['qB']*R['qC'],lambda R:R['qB']*(1-R['qB']-R['qC']),lambda R:R['qC']*(1-R['qB']-R['qC'])][order])
    if line in('coupled.py:apply:96','coupled.py:apply:108','coupled.py:apply:110','coupled.py:apply:112','coupled.py:apply:114'):
        ty=ptype(l['p']); assert not ty[1] and ty[2]==l['d'] and ty[3]==l['e']
        if line.endswith(':96'):
            (a,b),(c,h)=cap10(ty[2]),cap10(ty[3]); return D.pairavg(ty,[lambda P:(a-b*P['ti'])*(c-h*P['tj']),lambda P:P['tj']*(a-b*P['ti']),lambda P:P['ti']*(c-h*P['tj'])][order])
        if line.endswith(':110'): return D.pairavg(ty,lambda P:P['ti']*P['tj'])
        if line.endswith(':112'): return D.pairavg(ty,lambda P:1-4*abs(P['beta'][0])**2)
        if line.endswith(':114'): return D.pairavg(ty,lambda P:1-4*abs(P['beta'][1])**2)
        idx=[0]+[1+a for a,m in enumerate(ty[4]) if m]
        def f(P):
            v=np.array([np.sqrt(P['ti']*P['tj'])]+list(P['beta']),complex)[idx]; return np.real(np.outer(v.conj(),v))
        r=D.pairavg(ty,f); return r if np.shape(r) else np.zeros((len(idx),len(idx)))
    if line=='coupled.py:apply:143':
        def f(R): PA=D.proj; x=R['u']-PA(R['A'],R['u']); y=R['v']-PA(R['A'],R['v']); return D.gram([x,y])
        return E(l['d'],f)
    if line=='coupled.py:apply:145':
        def f(R):
            X=[R['g'],R['u'],R['v']]; G=D.gram(X); s=np.array([D.ip(D.psi,x) for x in X]); PX=[D.proj(R['A'],x)+D.proj(R['B'],x)+D.proj(R['C'],x) for x in X]
            FF=np.array([[D.ip(x,y) for y in PX] for x in X]); J=np.outer(s.conj(),s); return 200*np.real(2.1*(G-J)+3*J-FF)
        return E(l['d'],f)
    if line in('pencil.py:apply:90','pencil.py:apply:91'):
        def f(R): return D.gram([R['u'],R['v'],R['g']-R['u']-R['v'],R['Pu'],R['Pv'],np.sqrt(10*R['t'])*D.psi])
        if line.endswith('91'): return E(l['d'],lambda R:R['t']*f(R))
        a,b=cap10(l['d']); return E(l['d'],lambda R:(a-b*R['t'])*f(R))
    if line=='pencil.py:apply:94':
        a,b=cap10(l['j'])
        def f(R):
            w=R['Pu']; NCs=np.zeros(30,complex); NCs[R['NC']]=1; G=b*D.gram([w,R['t']*w,np.sqrt(10*R['t'])*(D.psi-NCs)]); G[1,1]+=R['t']*(a-b*R['t'])*np.real(D.ip(w,w)); return G
        return E(l['j'],f)
    if line=='fastcancel.py:apply:55':
        a,b,k=l['a'],l['b'],l['k']; s=0
        for P in D.pairs:
            if P['dest'] or P['m'][0]<2 or cls(P['d'])!=a or cls(P['e'])!=b: continue
            T=P['T'][0]; i,j=P['i'],P['j']; F=D.F; p=D.p
            x=np.array([F[y,i]/np.sqrt(p[y]*p[i]) for y in T]); z=np.array([F[y,j]/np.sqrt(p[y]*p[j]) for y in T])
            s+=P['w']*(810*np.sum(abs(np.sqrt(p[i])*x+k*np.sqrt(p[j])*z)**2)-180*(np.sum(abs(x*z)**2)-abs(np.vdot(x,z))**2))
        return s
    if line=='adjacent_mass.py:apply:61': return E(l['d'],lambda R:O(W(1,R['t'],R['mB'],R['mC'],R['qB'],R['qC'])))
    if line=='adjacent_mass.py:apply:62': return E(l['d'],[lambda R:R['mB']*R['qB']-R['t'],lambda R:R['mC']*R['qC']-R['t'],lambda R:(1-R['qB']-R['qC'])*(10-R['mB']-R['mC'])-R['t']][order])
    if line=='adjacent_mass.py:apply:72': k=l['i'][0]; return E(l['i'],lambda R:(10*k-9*R['mB'])*(9*R['mB']-10*(k-1)))
    if line=='adjacent_mass.py:apply:76':
        k=l['i'][0]; w=[lambda R:R['qB'],lambda R:R['qC'],lambda R:1-R['qB']-R['qC']][order//2]
        return E(l['i'],(lambda R:w(R)*(10*k-9*R['mB'])) if order%2==0 else (lambda R:w(R)*(9*R['mB']-10*(k-1))))
    if line=='adjacent_mass.py:apply:78':
        h,q=l['d']; return E(l['d'],(lambda R:(10*h-9*R['mB'])*(10*q-9*R['mC'])) if l['a1']==h else (lambda R:(9*R['mB']-10*(h-1))*(10*q-9*R['mC'])))
    if line=='coupled.py:Q:159': return 81-4*sum(R['qB']+R['qC'] for R in D.roots)/2        # Q = sum over ordered pairs; every root occurs in two orders
    raise KeyError(line)
KEYS={'coupled.py:apply:65':('d',),'coupled.py:apply:96':('p',),'adjacent_mass.py:apply:62':('d',),'adjacent_mass.py:apply:76':('i',)}
def specs(args):
    for a in args:
        z=a.split(':')
        rg=lambda t:range(int(t.split('-')[0]),int(t.split('-')[-1])+1)
        if z[0]=='stored':
            for i in rg(z[2]): yield a.split(':')[1]+':%d'%i,(lambda i=i,f=z[1]:config(i,file=f))
        elif z[0]=='seeds':
            for i in rg(z[1]): yield 'seed %d'%i,(lambda i=i,lf=(None if len(z)<3 else z[2]=='leaf'):config(i,leaf=lf))
        else:
            G=pickle.load(open(z[1],'rb')); G=G['graphs'] if isinstance(G,dict) else G
            for i in rg(z[2]):
                if i<len(G): yield z[1].split('/')[-1]+':%d'%i,(lambda i=i:config(1000+i,a=G[i]))
if __name__=='__main__':
    lim,out=float(sys.argv[1]),sys.argv[2]; M=Model(); rows={ln:M.rows(*ln) for ln in LINES}
    order={}                                      # position of a row among those appended by the same statement for the same object
    for (k,l),R in rows.items():
        n=Counter()
        for r in R:
            key=tuple(r.loc[z] for z in KEYS.get(l,())); order[k,l,r.index]=n[key]; n[key]+=1
    hit=defaultdict(int) if False else Counter(); worst=Counter(); bad=[]; neg=Counter(); used=[]
    for name,make in specs(sys.argv[3:]):
        if time.time()-T0>lim: break
        try: c=make()
        except (ValueError,AssertionError,IndexError) as e: print('skip',name,e); continue
        x=M.x(c); D=Direct(c); used.append((name,sorted(degree_classes(c)))); x_=abs(x)
        for (k,l),R in rows.items():
            for r in R:
                sc=M.scale(r,x)
                if sc<1e-10: continue
                hit[k,l,r.index]+=1; v=M.value(r,x)
                w=0.0 if k=='E' else witness(l,k,r,D,order[k,l,r.index]); err=np.max(abs(np.asarray(v)-np.asarray(w)))/(1+sc); worst[k,l]=max(worst[k,l],err)
                if err>1e-9: bad.append((name,k,l,r.index,err,np.max(abs(np.asarray(v)-np.asarray(w)))))
                if k=='I' and v<-1e-9*(1+sc): neg[k,l]+=1
    print('configurations',len(used),'%.0fs'%(time.time()-T0))
    for ln in LINES: print(ln[0],ln[1],'rows',len(rows[ln]),'nonzero in some configuration',sum((ln[0],ln[1],r.index) in hit for r in rows[ln]),'largest relative deviation %.1e'%worst[ln],'negative values (allowed on formal configurations)',neg[ln])
    print('deviations',len(bad),bad[:5]); pickle.dump(dict(hit=hit,used=used,bad=bad,worst=worst,neg=neg),open(out,'wb'))
