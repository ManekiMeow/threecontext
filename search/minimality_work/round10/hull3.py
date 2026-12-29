"""Can a mixture of genuine graphs meet the averaged dimension-19 model? Compared are only the events per degree type, the common-neighbour counts and the edges.
Seven counting identities hold for graphs and follow from the model equations, so seven reference statistics are left out. Column generation with the fast search and the search among symmetric graphs.
Weights of the statistics are capped at CAP (absolute value) by paid slack, so that statistics which no known graph has cannot get arbitrary weights. Only graphs with at most IMAX irregular pairs are used.
usage: hull3.py CAP IMAX ELO EHI KIND THR ROUNDS SECS SEED NPROC BATCH THREADS KEEP POOLFILES...   (0 300 for no window; pool files: graphs.txt or pickles of this script)"""
from gstat import *; import cg as _cg
if __name__=='__main__':
    a=sys.argv; CAP=float(a.pop(1)); IMAX=int(a.pop(1)); ELO,EHI,kind,thr,rounds,secs,seed,nproc,batch,threads,keep=int(a[1]),int(a[2]),a[3],float(a[4]),int(a[5]),float(a[6]),int(a[7]),int(a[8]),int(a[9]),int(a[10]),int(a[11]); t0=time.time(); M=Model(kind,thr); P=M.P; row=M.row; pool=[]; F=[]; seen=set()
    def add(k):
        q=counts(k); h=tuple(sorted(q.items()))
        if not ELO<=q[EDGE]<=EHI or irregular(q)>IMAX or h in seen: return False
        seen.add(h); pool.append(k); F.append(q); return True
    for f in a[12:]: [add(k) for k in (read_graphs(f) if f.endswith('.txt') else pickle.load(open(f,'rb'))['pool']) if classes(P,fk(k)) is not None]
    REF=[('n',1),('n',2),('s',0,1),('s',1,1),('t',3,3),('t',3,4),EDGE]+([('t',2,4)] if ELO==EHI else []); M.edges(ELO,EHI); M.independent(); eq,pos,blocks=M.eq,M.pos,M.blocks
    print('window',ELO,EHI,'graphs',len(pool),'classes',len(M.use),'equations',len(eq),'inequalities',len(pos),'blocks',len(blocks),'%.0fs'%(time.time()-t0),flush=True)
    src=open(os.path.join(HERE,'cg.py')).read(); ns=dict(_cg.__dict__); exec(src[src.index('def conic2'):src.index('def score')].replace('st.max_threads=1',f'st.max_threads={threads}').replace('q[u]=5','q[u]=5; [q.__setitem__(ix[i],CAP) for i in ix if i>=BASE+NG]'),ns); ns['CAP']=CAP
    for it in range(rounds):
        t=time.time(); K=len(pool); names=sorted(set(row)|{n for q in F for n in q},key=str); live=[n for n in names if n not in REF and (row.get(n) or any(q.get(n) for q in F))]; link=[{**row.get(n,{}),**{BASE+g:-F[g][n] for g in range(K) if F[g].get(n)},BASE+K+2*j:1.,BASE+K+2*j+1:-1.} for j,n in enumerate(live)]; ns['NG']=K
        r,x,ids=ns['conic2'](link+[{**{BASE+g:1. for g in range(K)},0:-1.}]+eq,pos,blocks,K+2*len(live),150,False); z=r.z; w=[x[BASE+g] for g in range(K)]; f={n:z[q]/max(1.,max(map(abs,link[q].values()))) for q,n in enumerate(live)}; z0=float(z[len(live)]); eps=float(r.x[-1]); marg=float(r.obj_val); slack={n:x[BASE+K+2*j]-x[BASE+K+2*j+1] for j,n in enumerate(live)}
        val=np.array([sum(f.get(n,0)*c for n,c in q.items()) for q in F]); mp={n:sum(x.get(i,0)*c for i,c in row[n].items()) for n in row}
        print(f'round {it} graphs {K} shift {eps:.3e} margin {1e6*marg:.3f}e-6 {r.status} res {r.r_prim:.0e} {r.r_dual:.0e} it {r.iterations} {time.time()-t:.0f}s weights',[(round(v,3),F[g][EDGE]) for g,v in enumerate(w) if v>.02],'edges %.2f'%mp[EDGE],'slack',{str(n).replace("'",''):round(v,4) for n,v in slack.items() if abs(v)>5e-4},flush=True)
        print('   inequality x1e6:',{str(n).replace("'",''):round(1e6*f[n],2) for n in live if mp.get(n,0)>.02},'<=',round(1e6*z0,2),flush=True)
        tag=f'hull3_{kind}_{ELO}_{EHI}_{IMAX}_{seed}'; pickle.dump(dict(f=f,z0=z0,eps=eps,margin=marg,pool=pool,w=w,point=mp,status=str(r.status),res=(r.r_prim,r.r_dual)),open(tag+'.pkl','wb')); g1=max([abs(f.get(n,0)) for n in row]+[1e-6])
        tables(tag+'_t.txt',P,f,z0,{n for n in row if row[n]},3*g1+1e-9,3*g1 if ELO>0 or EHI<300 else 0,ELO,EHI,IMAX); write_graphs(tag+'_s.txt',[pool[g] for g in [g for g,v in enumerate(w) if v>1e-4]+list(np.argsort(-val)[:500])])
        out,msg=fast(tag+'_t.txt',tag+'_s.txt',[seed*1000+it*10+j for j in range(nproc)],secs,20000,max(1e-7,5*eps)); sym=symmetric('T',tag+'_t.txt',[seed*1000+it*10+5+j for j in range(nproc)],secs,3000,max(1e-7,5*eps)); inw=lambda k:ELO<=counts(k)[EDGE]<=EHI and irregular(counts(k))<=IMAX; bs=max([v-z0 for v,k in sym if inw(k)]+[-1.]); above=sorted([(v,k) for v,k in out+sym if v>z0+1e-12 and inw(k)],key=lambda t:-t[0])
        if K>keep: o=sorted(range(K),key=lambda g:(-(w[g]>1e-5),-val[g]))[:keep]; pool=[pool[g] for g in o]; F=[F[g] for g in o]; seen={tuple(sorted(q.items())) for q in F}
        new=0; per={}
        sy=[(v,k) for v,k in sym if v>z0+1e-12 and inw(k)][:batch//4]
        for cap,lst in ((99,sy),(1,above),(3,above),(20,above)):
            for v,k in lst:
                if new>=batch: break
                y=tuple(sorted((n,c) for n,c in counts(k).items() if n[0]=='t'))
                if per.get(y,0)<cap and add(k): new+=1; per[y]=per.get(y,0)+1
        print(f'   search {msg[0][:52]} | best above bound {1e6*(above[0][0]-z0) if above else 0:.3f}e-6, best symmetric {1e6*bs:.3f}e-6, margin {1e6*marg:.3f}e-6, above {len(above)}, added {new}',flush=True)
        if not new: break
