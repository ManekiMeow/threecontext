"""Runs the official functions checkE.check / verify.keep on the STORED rows instead of a freshly built model (for comparison and mutation tests; not part of my verification).
model(case): object with the attributes the official code uses: eq, pos, blocks (lists with tags), ids, pairs, one."""
import os,sys,pickle,json,gc
os.environ['DEGREE30']='/tmp/claude-0/s/787916103361/scratchpad/astra2/search/degree30'; os.environ['H33_WORK']='/tmp/claude-0/s/787916103361/scratchpad/ctl'; sys.dont_write_bytecode=True
ELEM='/home/user/threecontext/search/minimality_work/round10/elementary'; sys.path[:0]=[ELEM]
import checkE,elem,importlib.util
def by_path(name,path): p=importlib.util.spec_from_file_location(name,path); m=importlib.util.module_from_spec(p); p.loader.exec_module(m); return m
verify=by_path('verify_elementary',ELEM+'/verify.py'); assert verify.filt.__file__==ELEM+'/filt.py' and checkE.__file__==ELEM+'/checkE.py' and elem.__file__==ELEM+'/elem.py'
import wsum as W, mytypes as T
class Pair:
    __slots__=('r','edges','d')
    def __init__(s,r,edges,d): s.r,s.edges,s.d=r,edges,d
    def degree(s,i=0): return s.d[i]
class Stub: pass
def model(case,m=None,lines=None):
    if m is None: m,lines=W.load()
    s=Stub(); s.ids=T.load(); s.one={0:1}; s.pairs={}; P={}
    for q,v in s.ids.items():
        if isinstance(q[0],tuple) and q[1:]==('r',):
            r={v:1}
            for k in T.images(q[0]): s.pairs[k]=Pair(r,k[1],T.degrees(k))
    tag={k:[(l,) for l in lines[k]] for k in 'EIG'}
    def rows(kind):
        p,j,v=(m[kind+x].tolist() for x in ('_p','_j','_v')); return [dict(zip(j[a:b],v[a:b])) for a,b in zip(p[:-1],p[1:])]
    E,I=rows('E'),rows('I'); n=len(I)-(case!='leaf')
    s.eq=elem.T(E,[tag['E'][h] for h in m['E_line'].tolist()]); s.pos=elem.T(I[:n],[tag['I'][h] for h in m['I_line'].tolist()[:n]]); g=rows('G'); B=[]; h=0
    for z in m['G_size'].tolist():
        b=[[None]*z for _ in range(z)]
        for a in range(z):
            for c in range(a+1): b[a][c]=b[c][a]=g[h]; h+=1
        B.append(b)
    s.blocks=elem.T(B,[tag['G'][h] for h in m['G_line'].tolist()]); return s
if __name__=='__main__':
    import time,resource; case=sys.argv[1]; t=time.time(); s=model(case); gc.collect(); gc.freeze(); print('model %.0fs'%(time.time()-t),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB',len(s.eq),len(s.pos),len(s.blocks),flush=True)
    K=verify.keep(s,case); print('keep',len(K),flush=True); keepz={}; f0,f1=checkE.vanish,checkE.interval
    def v(*a): z=f0(*a); keepz['zero']=z; print('vanish',len(z),'%.0fs'%(time.time()-t),flush=True); return z
    def i(*a): r=f1(*a); keepz['lohi']=r; print('interval',len(r[0]),len(r[1]),'%.0fs'%(time.time()-t),flush=True); return r
    checkE.vanish,checkE.interval=v,i; c,e,z=checkE.check(s,W.certificate(case),K); print(case,'c',c,'e',e,'vanish',z,'ratio',(c+e)/-c,'%.0fs'%(time.time()-t),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB',flush=True); pickle.dump(keepz,open(W.HERE+f'official_{case}.pkl','wb'))
