"""Compare every row of this part with its witness on formal configurations (contexts of ten events, random complex inner products with the right zeros and row sums).
usage: check.py SECONDS FIRST MODE
MODE   pool     own maximal triangle-free graphs (pool.pkl, made by walk2.cpp and cover.py: 294 graphs with nearly all pair types); sums of squares by Lagrange's identity
       squares  the same graphs, sums of squares added up explicitly (slower)
       stored, stored2   graphs.txt, graphs2.txt;   leaf, bench   generator of bench.py (with a leaf / any)
Writes cov_MODE_FIRST.pkl: rows met with nonzero terms, largest deviations, classes, variables met."""
import sys,time,pickle; t0=time.time(); W0='/tmp/claude-0/s/787916103361/scratchpad/review'; sys.path[:0]=[W0,W0+'/words']
from bench import *; import witness as WT; from witness import witness; from scipy import sparse
EC,RW='edge_commutator.py:build:%d','rootwords.py:%s'
LINES=[('G',EC%68),('G',EC%107),('G',EC%120),('G',EC%134)]+[('E',EC%k) for k in (82,83,84,85,139,140)]+[('E',RW%k) for k in ('build:195','link:224','link:225','link:238','root:161','root:169','root:176')]+[('G',RW%k) for k in ('matrix:136','pairs:219')]+[('I',RW%k) for k in ('root:163','root:164','root:167')]
def params(q,loc,m):
    """the parameters of a row: degree class (edge class), and its number m among the rows of that class"""
    return ((loc.get('d'),loc.get('h')) if q.endswith('build:68') else loc.get('d'))
class Rows:
    """all rows of this part as one sparse matrix; a Gram block is stored entry by entry"""
    def __init__(s,M):
        s.R={l:M.rows(*l) for l in LINES}; s.key={}; s.at={}; I,J,V=[],[],[]; n=0; s.nv=max(M.ids.values())+1; fam=[]; s.fam={}
        for l in LINES:
            cnt=Counter()
            for r in s.R[l]:
                k=params(l[1],r.loc,0); s.key[l,r.index]=(k,cnt[k]); cnt[k]+=1; E=[e for w in r.form for e in w] if l[0]=='G' else [r.form]; s.at[l,r.index]=(n,n+len(E))
                for e in E:
                    for i,c in e.items(): I.append(n); J.append(i); V.append(float(c))
                    n+=1
                names={EC%83:('edge_comm',),EC%84:('comm_uz',)}.get(l[1])
                if names:                                   # the part of the row that belongs to these variables
                    s.fam[l,r.index]=n
                    for i,c in r.form.items():
                        q=M.inv.get(i)
                        if isinstance(q,tuple) and len(q)>1 and q[1] in names: I.append(n); J.append(i); V.append(float(c))
                    n+=1
        s.A=sparse.csr_matrix((V,(I,J)),shape=(n,s.nv)); s.S=abs(s.A); s.vars=np.zeros(s.nv,bool); s.vars[s.A.indices]=True
    def evaluate(s,x): s.v=s.A@x; s.s=s.S@abs(x)
    def get(s,l,r):
        a,b=s.at[l,r.index]; v,t=s.v[a:b],s.s[a:b].max(); n=len(r.form); return (v.reshape(n,n) if l[0]=='G' else v[0]),t
def compare(Q,W,stat,rows,tol=1e-9):
    """assert that every row has the value of its witness"""
    Z=lambda n:np.zeros((n,n))
    for l in LINES:
        for r in Q.R[l]:
            k,m=Q.key[l,r.index]; v,s=Q.get(l,r); q=l[1]
            def ok(a,b):
                a,b=np.array(a,float),np.array(b,float); dev=abs(a-b).max(); assert dev<=tol*(1+s),(l,r.index,r.loc.get('d'),a,b); stat[l]=max(stat.get(l,0),dev)
                if s>1e-9: rows[l].add(r.index)
            if q==EC%68: ok(v,W.get(('68',)+k,Z(5)))
            elif q in (EC%107,EC%120,EC%134): ok(v,W.get((q[-3:],k),Z(len(r.form))))
            elif q==EC%83: ok(v,0); a=Q.v[Q.fam[l,r.index]]; ok(a,W.get(('83',k,m,'edges'),0)); ok(v-a,-W.get(('83',k,m,'rest'),0))
            elif q==EC%84: ok(v,0); a=Q.v[Q.fam[l,r.index]]; ok(a,W['84','left']); ok(v-a,-W['84','right'])
            elif q==EC%139: ok(v,0); ok(W['139',m,'V+z'],W['139',m,'w'])
            elif q in (EC%82,EC%85,EC%140,RW%'build:195',RW%'link:224',RW%'link:225',RW%'link:238',RW%'root:161'): ok(v,0)
            elif q==RW%'root:169': side='bc'[m]; assert side==r.loc['side']; ok(v,0); ok(W.get(('169',k,side,'left'),0),W.get(('169',k,side,'partners'),0)+W.get(('169',k,side,'root'),0))
            elif q==RW%'root:176': ok(v,0); ok(W.get(('176',k,'left'),0),W.get(('176',k,'partners'),0)+W.get(('176',k,'root'),0))
            elif q==RW%'matrix:136': n=(15,7,3,2,2,2)[m]; assert len(r.form)==n; ok(v,W.get((('gram',k),('F',k),('tr',k,'a'),('tr',k,'b'),('tr',k,'c'),('nb',k))[m],Z(n)))
            elif q==RW%'pairs:219':
                n=len(r.form); ok(v[:4,:4],W.get(('219',k,'top'),Z(4))); g=v[4:,4:]; assert abs(g-np.diag(np.diag(g))).max()<1e-12 and abs(v-v.T).max()<1e-12
                srt=lambda L:sorted(L,key=lambda c:tuple(np.round(np.array(c)[::-1],7)+0.)); a=srt([tuple(v[4+j,:4])+(v[4+j,4+j],) for j in range(n-4) if v[4+j,4+j]>1e-9]); b=srt([tuple(c) for f,c in W.items() if f[:2]==('219',k) and f[2]!='top']); assert len(a)==len(b),(k,len(a),len(b))
                if a: ok(a,b)
                assert all(abs(v[4+j,:4]).max()<1e-12 for j in range(n-4) if v[4+j,4+j]<1e-9)
            elif q in (RW%'root:163',RW%'root:164',RW%'root:167'): ok(v,W.get((q[-3:],k,r.loc['side']),0))
            else: raise ValueError(q)
if __name__=='__main__':
    T,first,mode=float(sys.argv[1]),int(sys.argv[2]),sys.argv[3]; WT.FAST=mode=='pool'; M=Model(); Q=Rows(M); rows={l:set() for l in LINES}; stat={}; n=0; D=Counter(); k=first; leaf=0; used=[]; met=np.zeros(Q.nv,bool)
    if mode in('pool','squares'): from graphs import matrix; pool=pickle.load(open(W0+'/words/pool.pkl','rb'))
    while time.time()-t0<T:
        if mode in('pool','squares') and k>=len(pool): break
        try: cfg=config(k,a=matrix(pool[k])) if mode in('pool','squares') else config(k,leaf=True if mode=='leaf' else None) if mode in('leaf','bench') else config(k,file='graphs.txt' if mode=='stored' else 'graphs2.txt')
        except (ValueError,AssertionError,IndexError): cfg=None
        k+=1
        if cfg is None: continue
        x=M.x(cfg); Q.evaluate(x); W=witness(cfg); compare(Q,W,stat,rows); n+=1; dc=degree_classes(cfg); D.update(dc); leaf+=any(1 in d for d in dc); used.append(k-1); met|=abs(x)>1e-12
    print(mode,first,'to',k-1,'configurations',n,'with a leaf',leaf,'classes',len(D),'variables of these rows',int(Q.vars.sum()),'met',int((Q.vars&met).sum()),'%.0fs'%(time.time()-t0)); [print('  ',l[0],l[1],'rows met',len(rows[l]),'of',len(Q.R[l]),'largest deviation %.1e'%stat[l]) for l in LINES]
    pickle.dump(dict(rows=rows,stat=stat,n=n,leaf=leaf,D=D,used=used,mode=mode,first=first,next=k,met=met),open(W0+'/words/cov_%s_%d.pkl'%(mode,first),'wb'))
