"""for every line: rows, rows with a nonzero variable in one of my graphs, share of the (row, coefficient) pairs whose variable was nonzero"""
from cover0 import *; import glob; M=Model(); Z={}
for w in ('class','types','base'):
    A=[pickle.load(open(f,'rb')) for f in glob.glob('cover_%s_*.pkl'%w)]
    if A: Z[w]=(np.any([a[0] for a in A],axis=0),len(set().union(*(a[1] for a in A))))
print({w:v[1] for w,v in Z.items()})
kind_of=lambda l:'base' if l in P['base'] else 'types' if any(q in l for q in ('d19.py:apply:43','d19.py:apply:48','d19.py:apply:51','d19.py:apply:52','coupled.py:apply:96','coupled.py:apply:108','coupled.py:apply:110','coupled.py:apply:112','coupled.py:apply:114','curvature.py:apply:46','curvature.py:apply:47','curvature.py:apply:49','curvature.py:apply:62')) else 'class'
for part,txt in P.items():
    for l in txt.split('\n'):
        k,q=l.split(' ',1); w='class' if 'twice' in l else kind_of(l); z=Z.get(w)
        if z is None or 'exchange' in l or 'link' in l: continue
        rows=M.rows(k,q); a=b=c=0; void=0
        for r in rows:
            V={i for e in ([e for u in r.form for e in u] if k=='G' else [r.form]) for i in e}; h=sum(z[0][i] for i in V); a+=len(V); b+=h; c+=h>0; void+=str(r.loc.get('d')) in ('(1, 2)','(2, 1)') and h==0
        print('%-8s %-42s rows %6d met %6d (never met, class (1,2)/(2,1): %d) coefficients seen %.3f'%(part,l,len(rows),c,void,b/a))
