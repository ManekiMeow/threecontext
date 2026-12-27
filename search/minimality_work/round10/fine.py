"""Can a mixture of genuine graphs satisfy the averaged dimension-19 model? All pair statistics are compared. Column generation with a large pool,
weights capped at CAP by paid slack, fast search (price4.cpp) and search among symmetric graphs (symsearch.cpp).
usage: fine.py CAP IMAX ELO EHI TAG ROUNDS SECS SEED NPROC BATCH THREADS KEEP NEWCLASSES POOLFILES...
Only graphs with ELO to EHI edges and at most IMAX irregular pairs are used."""
import sys,subprocess; from cg import *; import cg as _cg; from gstat import symmetric,counts,irregular,EDGE,HERE
d=pickle.load(open('none.pkl','rb')); P=d['pairs']
def fk(k): g=Gr.__new__(Gr); g.n=[list(r) for r in k]; return g
mult={}
for k,q in P.items():
    if q[0]: i=next(iter(q[0])); mult[i]=mult.get(i,0)+1
idn={i:n for n,i in enumerate(sorted(mult))}
def tables(path,price,zs,miss):
    with open(path,'w') as f:
        f.write(f'B {zs:.15g}\nW 0 30\nI {IMAX} 3e-5\nQ 3e-5 {ELO} {EHI}\n')
        for k,q in P.items():
            if not q[0]: continue
            i=next(iter(q[0])); p=price.get(i,miss)/mult[i]; n=k[2]
            if k[0]==(0,0): f.write('s %d %.15g %d\n'%(int(''.join(map(str,n[1]+n[2]))),p*4*10/5400,idn[i]))
            else: e=int(bool(k[1])); f.write('c %d %.15g %d\n'%(e*100000+n[0][1]*10000+n[1][0]*1000+n[2][0]*100+n[2][1]*10+n[2][2],p*2*9/5400,idn[i]))
def inside(k): q=counts(k); return irregular(q)<=IMAX and ELO<=q[EDGE]<=EHI
def graphs(path,keys):
    with open(path,'w') as f:
        for k in keys: f.write(' '.join(str(x) for r in k for x in r)+'\n')
IMAX,ELO,EHI=[int(sys.argv.pop(2)) for _ in range(3)]; CAP,tag,rounds,secs,seed,nproc,batch,threads,keep,newc=float(sys.argv[1]),sys.argv[2],int(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]),int(sys.argv[6]),int(sys.argv[7]),int(sys.argv[8]),int(sys.argv[9]),int(sys.argv[10])
if __name__=='__main__':
    t0=time.time(); src=open(HERE+'/cg.py').read(); ns=dict(_cg.__dict__)
    exec(src[src.index('def master'):src.index('def score')].replace('st.max_threads=1',f'st.max_threads={threads}').replace('q[u]=5','q[u]=5; [q.__setitem__(ix[i],CAP) for i in ix if i>=BASE+NG]')
         .replace("for g,c in enumerate(cols) if i in c}} for i in U]; ","for g,c in enumerate(cols) if i in c},BASE+len(cols)+2*j:1.,BASE+len(cols)+2*j+1:-1.} for j,i in enumerate(U)]; globals().update(NG=len(cols)); ").replace('conic2(E,pos,blocks,len(cols),iters,verbose)','conic2(E,pos,blocks,len(cols)+2*len(U),iters,verbose)'),ns); ns['CAP']=CAP
    def fast(tab,st,seeds,limit,scale):
        ps=[subprocess.Popen(['./price4',tab,st,str(s),str(secs),str(limit),str(scale)],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True) for s in seeds]; out=[]
        for p in ps:
            for l in p.communicate()[0].splitlines(): q=l.split(); x=list(map(int,q[1:])); out.append((float(q[0]),tuple(tuple(x[3*v:3*v+3]) for v in range(30))))
        return out
    pool=[]; C=[]; seen=set(); U=set()
    def add(k,lim):
        c=classes(P,fk(k))
        if c is None or not inside(k) or len([i for i in c if i not in U])>lim: return False
        h=tuple(sorted(c.items()))
        if h in seen: return False
        seen.add(h); pool.append(k); C.append(c); U.update(c); return True
    for n,f in enumerate(sys.argv[11:]):
        o=pickle.load(open(f,'rb')); K=o['pool'] if isinstance(o,dict) else [k for k,v in zip(o[0],o[1]) if v>0]
        for k in K: add(k,10**9 if n==0 else 0)
    print('graphs',len(pool),'classes',len(U),'%.0fs'%(time.time()-t0),flush=True)
    for it in range(rounds):
        t=time.time(); r,w,price,zs,size=ns['master'](d,C,150); eps=float(r.x[-1]); marg=float(r.obj_val); sc=[score(price,zs,c)[0] for c in C]
        print(f'round {it} graphs {len(C)} classes {len(price)} shift {eps:.3e} margin {1e6*marg:.2f}e-6 {r.status} res {r.r_prim:.0e} {r.r_dual:.0e} it {r.iterations} {time.time()-t:.0f}s weights',[(round(v,3),counts(pool[g])[EDGE],irregular(counts(pool[g]))) for g,v in sorted(enumerate(w),key=lambda t:-t[1])[:8] if v>.01],flush=True)
        pickle.dump(dict(pool=pool,w=list(map(float,w)),eps=eps,margin=marg,price=price,zs=zs,status=str(r.status)),open(f'fine_{tag}.pkl','wb'))
        tg=f'fine_{tag}'; tables(tg+'_t.txt',price,zs,0.); top=[g for g,v in enumerate(w) if v>1e-4]+sorted(range(len(C)),key=lambda g:-sc[g])[:300]; graphs(tg+'_s.txt',[pool[g] for g in dict.fromkeys(top)])
        out=fast(tg+'_t.txt',tg+'_s.txt',[seed*1000+it*10+j for j in range(nproc)],20000,max(1e-7,marg)); sym=symmetric('F',tg+'_t.txt',[seed*1000+it*10+5+j for j in range(nproc)],secs,3000,max(1e-7,marg)); out=sorted([(v,k) for v,k in out+sym if v>zs and inside(k)],key=lambda t:-t[0])
        if len(C)>keep:
            o=sorted(range(len(C)),key=lambda g:(-(w[g]>1e-6),-sc[g]))[:keep]; pool=[pool[g] for g in o]; C=[C[g] for g in o]; seen={tuple(sorted(c.items())) for c in C}; U=set().union(*C)
        n0=len(U); new=0; bs=max([v for v,k in sym if inside(k)]+[zs])-zs; near=lambda k,q:sum((x^y).bit_count() for r1,r2 in zip(k,q) for x,y in zip(r1,r2))<9; A=[]
        for lim in (0,2,newc):
            for v,k in out:
                if new>=batch or len(U)>n0+newc*8 and lim: break
                if any(near(k,q) for q in A[-60:]): continue
                if add(k,lim): new+=1; A.append(k)
        print(f'   best above bound {1e6*(out[0][0]-zs) if out else 0:.2f}e-6, best symmetric {1e6*bs:.2f}e-6, margin {1e6*marg:.2f}e-6, above {len(out)}, added {new}, new classes {len(U)-n0}',flush=True)
        if not new: break
