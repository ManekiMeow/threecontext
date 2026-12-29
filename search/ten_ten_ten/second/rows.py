"""Writes the rows of the averaged model as plain integer arrays. This is the only step of the second verification that runs the code of the model.
usage: rows.py [DIR]     writes model.npz (rows), model.json (program lines), names.pkl (names of the variables) to DIR (default: this directory). About two minutes, 2 GB."""
import os,sys,json,pickle,time,resource; from array import array; import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.dirname(HERE)); import elem
def main(out):
    t=time.time(); s=elem.problem(sorted((a,b) for a in range(1,10) for b in range(1,10) if a+b<=10 and max(a,b)>1),False,'leaf'); nv=len(s.ids)
    assert sorted(s.ids.values())==list(range(nv)) and s.ids['moment',(),(),()]==0; res=dict(nv=nv); lines={}
    for kind,rows in (('E',s.eq),('I',s.pos),('G',s.blocks)):
        names=[elem.line(x) for x in rows.tags]; assert len(names)==len(rows); L=lines[kind]=sorted(set(names)); num={l:i for i,l in enumerate(L)}; P,J,V=array('q',[0]),array('i'),array('q'); size=[]
        for f in rows:
            if kind=='G':                                    # lower triangle a >= b, row by row; the matrix must be symmetric
                n=len(f); size.append(n); clean=lambda e:{x:c for x,c in e.items() if c}; assert all(len(r)==n for r in f) and all(clean(f[a][b])==clean(f[b][a]) for a in range(n) for b in range(a)); f=[f[a][b] for a in range(n) for b in range(a+1)]
            else: f=[f]
            for e in f:
                for x,c in e.items():
                    assert type(x) is int and 0<=x<nv and type(c) is int and abs(c)<2**62
                    if c: J.append(x); V.append(c)
                P.append(len(J))
        res.update({kind+'_line':np.array([num[l] for l in names],np.int32),kind+'_p':np.array(P,np.int64),kind+'_j':np.array(J,np.int32),kind+'_v':np.array(V,np.int64)})
        if kind=='G': size=np.array(size); res.update(G_size=size,G_first=np.concatenate([[0],np.cumsum(size*(size+1)//2)]))        # block i has the entries G_first[i] .. G_first[i+1]-1
        print(kind,len(rows),'rows,',len(J),'coefficients',flush=True)
    np.savez(os.path.join(out,'model.npz'),**res); json.dump(lines,open(os.path.join(out,'model.json'),'w')); pickle.dump(dict(s.ids),open(os.path.join(out,'names.pkl'),'wb'),protocol=4)
    print('done %.0fs'%(time.time()-t),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB')
if __name__=='__main__': main(sys.argv[1] if len(sys.argv)>1 else HERE)
