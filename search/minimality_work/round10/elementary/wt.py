"""share of the certificate per source line. usage: wt.py MODEL SOL.npz [mod,mod]"""
from red import *
from collections import Counter
m=load(sys.argv[1]); d=np.load(sys.argv[2]); sel=sys.argv[3].split(',') if len(sys.argv)>3 else None; mx=lambda X:np.maximum(1,abs(X).max(axis=1).toarray().ravel()); wp=d['yp']*mx(m.P); w=mx(m.B); g=m.diag; tr=np.zeros(len(m.sizes)); np.add.at(tr,m.blk[g],(d['yb']*w)[g]); tot=wp.sum()+tr.sum(); C=Counter()
for t,x in zip(m.tags['pos'],wp): C[t if sel else t.split(':')[0]]+=x/tot
for t,x in zip(m.tags['blk'],tr): C[t if sel else t.split(':')[0]]+=x/tot
for k,v in C.most_common(): 
    if not sel or k.split(':')[0].replace('.py','') in sel: print(f'{k:36s} {v:.1e}')
