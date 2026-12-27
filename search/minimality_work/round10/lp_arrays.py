"""Sparse arrays of the model of a full.py run. usage: arr.py TAG   writes cert/TAG_arr.npz, TAG_ids.pkl, TAG_pairs.pkl, TAG_pat.npz (structural nonzero pattern of the Gram blocks)"""
import sys,json,time,pickle; from array import array; import numpy as np
import os; S=os.environ.get('H33_WORK','.')+'/'; sys.path.insert(0,S+'split'); tag=sys.argv[1]; sys.argv=['full.py']+json.load(open(S+f'split/{tag}.args.json')); import full; t=time.time(); s=full.model()
def rows(rs):
    p,j,v=array('q',[0]),array('i'),array('d')
    for r in rs:
        for i,c in r.items():
            if c: j.append(i); v.append(float(c)); assert type(c) is int and abs(c)<2**53
        p.append(len(j))
    return np.array(p),np.array(j,dtype=np.int32),np.array(v)
out={}; out['eq_p'],out['eq_j'],out['eq_v']=rows(s.eq); out['pos_p'],out['pos_j'],out['pos_v']=rows(s.pos); sizes=[]; pat=array('b')
def tri():
    for b in s.blocks:
        n=len(b); sizes.append(n)
        for j in range(n):
            for i in range(j+1): pat.append(any(b[i][j].values())); yield b[i][j]
out['blk_p'],out['blk_j'],out['blk_v']=rows(tri()); out['sizes']=np.array(sizes); out['pat']=np.array(pat,dtype=bool); np.savez(f'{tag}_arr.npz',**out)
pickle.dump(s.ids,open(f'{tag}_ids.pkl','wb'),protocol=4); pickle.dump({k:(dict(p.r),None,None) for k,p in s.pairs.items()},open(f'{tag}_pairs.pkl','wb'),protocol=4); print('done %.0fs'%(time.time()-t),{k:v.shape for k,v in out.items()})
