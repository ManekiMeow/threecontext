"""Witness values (direct.py) against the stored rows on formal configurations.
usage: compare.py OUT.pkl spec [spec ...]     spec: seed | leaf:seed | noleaf:seed | FILE:k (FILE graphs.txt or graphs2.txt) | npz:PATH:k (adjacency matrices stored by graphs.py)
prints per configuration the largest deviation; stores which rows had a nonzero value"""
import expected as EX, direct as Dm, time, pickle, sys; from expected import *; from scipy import sparse
def rows_with_keys():
    """(line key, row, direct key or list of direct keys)"""
    out=[]; orb=EX.orbits(); short=lambda t:(EX.label(t)[0],(*EX.degrees(t),(t[2][1][2],t[2][2][2])))
    for key in MINE:
        rows=M.rows(*key); n=Dm.KEY[key]; inv=defaultdict(list)
        if n in('c46','c47','c49','c62'):
            for k0,L in orb.items():
                for t in L:
                    k,i,j,nn,m,pr,A=EX.parts(t)
                    if n=='c46': f=lin((100,R(t)),(-90,T(t,0)),(-90,T(t,1)),(81,pr),(-100,var('four','path_norm',k))); inv[canon(f)].append(short(t))
                    elif n=='c49':
                        for a in (1,2): inv[canon(lin((16,R(t)),(-9,T(t,0)),(-9,T(t,1)),(54,EX.path(t,a))))].append((short(t),a-1))
                    elif n=='c47': inv[canon([[lin((10,T(t,0)),(-9,pr)),A],[A,lin((10,T(t,1)),(-9,pr))]])].append(short(t))
                    else:
                        x,y=lin((10,EX.cross(t,1))),lin((10,EX.cross(t,2))); z={}
                        u=lin((10,var('four','norm',k,i))) if nn else z; v=lin((10,var('four','norm',k,j))) if m else z; g=lin((10,var('four','mix',k))) if nn and m else z; a=lin((10,var('four','path_mix',k,i))) if nn else z; b=lin((10,var('four','path_mix',k,j))) if m else z
                        B=[[lin((10,pr)),x,y,A],[x,u,g,a],[y,g,v,b],[A,a,b,lin((10,var('four','path_norm',k)))]]; I=[q for q,w in enumerate((1,nn,m,1)) if w]; inv[canon([[B[p][q] for q in I] for p in I])].append((short(t),tuple(I)))
        else:
            for k,v in expand(EXP[key]).items():
                for c in v: inv[c].append(k)
        for r in rows: ks=inv[canon(r.form)]; assert ks,(key,r.index); out.append((key,r,ks))
    return out
class Compare:
    def __init__(s):
        s.items=rows_with_keys(); I,J,V=[],[],[]; s.slot=[]; n=0
        for key,r,ks in s.items:
            m=r.form if key[0]=='G' else [[r.form]]; s.slot.append((n,len(m)))
            for q in m:
                for e in q:
                    for i,c in e.items(): I.append(n); J.append(i); V.append(float(c))
                    n+=1
        s.A=sparse.csr_matrix((V,(I,J)),shape=(n,max(M.ids.values())+1)); s.B=abs(s.A); s.seen=np.zeros(len(s.items),bool)
    def run(s,cfg,name,verbose=True):
        x=M.x(cfg); val=s.A@x; sc=s.B@abs(x); D=Dm.Dir(cfg).compute(); dev=defaultdict(float); cnt=Counter(); neg=Counter(); used=0
        for num,((key,r,ks),(o,m)) in enumerate(zip(s.items,s.slot)):
            v=val[o:o+m*m].reshape(m,m); q=sc[o:o+m*m].max(); d=D[Dm.KEY[key]]; n=Dm.KEY[key]
            for k in ks[:1] if q<=1e-12 else ks:
                if n=='c62': w=d.get(k[0],0); w=w if np.isscalar(w) else w[np.ix_(k[1],k[1])]
                elif n in('d73','c69','c71'): w=d['all']
                else: w=d.get(k,0)
                e=abs(v-w).max(); dev[key]=max(dev[key],e/q if q>1e-9 else e)
            if q>1e-9:
                cnt[key]+=1; s.seen[num]=True
                if key[0]=='I' and v[0,0]<-1e-9*(1+q): neg[key]+=1
                if key[0]=='G' and np.linalg.eigvalsh(v)[0]<-1e-9*(1+q): neg[key]+=1
        s.dev=dev; s.cnt=cnt; s.neg=neg; w=max(dev,key=dev.get)
        if verbose: print(name,'edges',int(cfg.adj.sum())//2,'classes',len({(int(cfg.adj[i,cfg.ctx[b]].sum()),int(cfg.adj[i,cfg.ctx[c]].sum())) for i in range(30) for b in range(3) for c in range(3) if len({b,c,i//10})==3}),'nonzero rows',sum(cnt.values()),'largest relative deviation %.1e'%dev[w],w,flush=True)
        return dev,cnt,neg
def spec(s):
    p=s.split(':')
    if p[0]=='npz': a=np.load(p[1])['a'][int(p[2])]; return config(int(p[2]),a=a)
    if p[0]=='leaf': return config(int(p[1]),leaf=True)
    if p[0]=='noleaf': return config(int(p[1]),leaf=False)
    if p[0].endswith('.txt'): return config(int(p[1]),file=p[0])
    return config(int(p[0]))
if __name__=='__main__':
    LIMIT=float(os.environ.get('LIMIT','95')); t=time.time(); C=Compare(); print('rows',len(C.items),'%.0fs'%(time.time()-t),flush=True); tot=defaultdict(float); num=Counter(); neg=Counter(); names=[]
    for a in sys.argv[2:]:
        try: c=spec(a)
        except (ValueError,AssertionError) as e: print(a,'skipped',e); continue
        dev,cnt,ng=C.run(c,a); names.append(a)
        for k in cnt: tot[k]=max(tot[k],dev[k]); num[k]+=cnt[k]; neg[k]+=ng[k]
        if time.time()-t>LIMIT: print('time'); break
    pickle.dump((names,C.seen,dict(tot),num,neg),open(sys.argv[1],'wb'))
    first=0
    for k in MINE: n=M.count[k]; print(k[0],k[1],'rows',n,'nonzero somewhere',int(C.seen[first:first+n].sum()),'tests',num[k],'largest relative deviation %.1e'%tot[k],'negative on the indefinite F:',neg[k]); first+=n
