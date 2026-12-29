"""Turns the stored rows (review/rows/*.pkl) into compact arrays; reads only pickled dicts, imports no code of the authors.
usage: compact.py   writes model.npz (CSR arrays) and model.json (names of lines, sizes).  Every coefficient is checked to be a Python int."""
import pickle,glob,os,json,time,resource,gc,sys
import numpy as np
from array import array
R='/tmp/claude-0/s/787916103361/scratchpad/review/rows/'; HERE=os.path.dirname(os.path.abspath(__file__))+'/'
def main():
    t=time.time(); n=pickle.load(open(R+'names.pkl','rb')); count=n['count']; nv=max(n['ids'].values())+1; assert nv==len(n['ids']); del n; gc.collect()
    out={}; lines={}; total={k:sum(c for (a,l),c in count.items() if a==k) for k in 'EIG'}
    for kind in 'EIG':
        N=total[kind]; got=[None]*N; lineno=np.full(N,-1,np.int32); L=sorted(l for k,l in count if k==kind); lines[kind]=L
        for h,l in enumerate(L):
            data=pickle.load(open(R+kind+'_'+l.replace(':','_')+'.pkl','rb')); assert len(data)==count[kind,l]
            for i,f,_ in data:
                assert type(i) is int and 0<=i<N and lineno[i]<0; lineno[i]=h; j,v=array('i'),array('q')
                if kind!='G':
                    for a,c in f.items(): assert type(a) is int and 0<=a<nv and type(c) is int and c and abs(c)<2**62; j.append(a); v.append(c)
                    got[i]=(j,v)
                else:                                   # lower triangle a>=b, row by row; the matrix must be symmetric
                    m=len(f); p=array('i',[0])
                    for a in range(m):
                        assert len(f[a])==m
                        for b in range(a+1):
                            e=f[a][b]; assert e==f[b][a],('not symmetric',i,a,b)
                            for x,c in e.items(): assert type(x) is int and 0<=x<nv and type(c) is int and c and abs(c)<2**62; j.append(x); v.append(c)
                            p.append(len(j))
                    got[i]=(m,p,j,v)
            del data; gc.collect()
        assert (lineno>=0).all() and all(g is not None for g in got)     # every index 0..N-1 occurs exactly once
        out[kind+'_line']=lineno
        if kind!='G':
            out[kind+'_p']=np.cumsum([0]+[len(g[0]) for g in got]); out[kind+'_j']=np.concatenate([np.frombuffer(g[0],np.int32) for g in got if len(g[0])]); out[kind+'_v']=np.concatenate([np.frombuffer(g[1],np.int64) for g in got if len(g[1])])
        else:
            size=np.array([g[0] for g in got]); out['G_size']=size; ent=np.concatenate([np.diff(np.frombuffer(g[1],np.int32)) for g in got]); out['G_p']=np.concatenate([[0],np.cumsum(ent)]); out['G_first']=np.concatenate([[0],np.cumsum(size*(size+1)//2)])   # block i has the entries G_first[i]..G_first[i+1]-1
            out['G_j']=np.concatenate([np.frombuffer(g[2],np.int32) for g in got if len(g[2])]); out['G_v']=np.concatenate([np.frombuffer(g[3],np.int64) for g in got if len(g[3])])
        del got; gc.collect(); print(kind,N,'rows',len(out[kind+'_j']),'coefficients, largest',abs(out[kind+'_v']).max(),'%.0fs'%(time.time()-t),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB',flush=True)
    np.savez(HERE+'model.npz',nv=nv,**out); json.dump(lines,open(HERE+'model.json','w')); print('done %.0fs'%(time.time()-t))
main()
