# Consistency of THM S18 / [K2] / COR with all seven examples.
from lib import *
import numpy as np
names=["H33","point-C","point-B","B-C","10_11_29","11_11_16","11_11_14"]
for nm,R in zip(names,all_examples()):
    ctx=np.array(R.ctx); sizes={int(k):int((ctx==k).sum()) for k in set(R.ctx)}
    c=np.array(R.c)
    for a in sizes:
        if sizes[a]!=10: continue
        A=[i for i in range(R.n) if ctx[i]==a]; nrig=int(sum(abs(9*c[i]-1)<1e-9 for i in A))
        for y in sizes:
            if y==a: continue
            z=[k for k in sizes if k not in (a,y)][0]
            d=pairdata(R,a,y)
            k=1+d['cap'].shape[1] if d['cap'] is not None and d['cap'].ndim==2 else None
            nb=len(d['kap']); sec=d['secX'].shape[1]
            tag='S18' if (nb==8 and sec==1 and d['cap'].shape[1]==0) else ''
            print(f"{nm}: A={a}(10, {nrig} rigid) Y={y}({sizes[y]}) Z={z}({sizes[z]}): k={k} blocks={nb} A-sector={sec} {tag}"
                  + (f"  -> |Z|={sizes[z]} (THM S18 needs >=12; >=13 if >=5 non-rigid)" if tag else '')
                  + (f"  -> [K2]: rigid={nrig}>=8, others {sizes[y]},{sizes[z]} >= 12" if k==2 else ''))
