"""merge the results of check.py (cov_*.pkl) and list the rows that never had a nonzero term"""
import glob; from check import *
M=Model(); Q=Rows(M); rows={l:set() for l in LINES}; stat={}; met=np.zeros(Q.nv,bool); N=Counter(); leaf=0; D=Counter()
for f in sorted(glob.glob(W0+'/words/cov_*_*.pkl')):
    c=pickle.load(open(f,'rb'))
    if 'met' not in c: continue
    N[c['mode']]+=c['n']; leaf+=c['leaf']; D.update(c['D']); met|=c['met']
    for l in LINES: rows[l]|=c['rows'][l]; stat[l]=max(stat.get(l,0),c['stat'].get(l,0))
print('configurations',dict(N),'total',sum(N.values()),'with a leaf',leaf,'classes',len(D),'never:',sorted(set(degs) - set(D)) if 0 else sorted({r.loc['d'] for r in Q.R[('G',EC%120)]}-set(D))); print('variables of the rows met',int((met&Q.vars).sum()),'of',int(Q.vars.sum())); fam=Counter(); F2=Counter()
for i in np.flatnonzero(Q.vars):
    n=M.inv.get(i); f=(n[1] if n[0] in('four','d19') else 'pair:'+(str(n[1]) if isinstance(n[1],str) else 'entry')) if isinstance(n,tuple) and len(n)>1 else str(n); F2[f]+=1; fam[f]+=not met[i]
print('variables never met by family',{k:'%d of %d'%(v,F2[k]) for k,v in fam.items() if v})
for l in LINES:
    miss=[(Q.key[l,r.index][0],Q.key[l,r.index][1]) for r in Q.R[l] if r.index not in rows[l]]; print(l[0],l[1],'met',len(rows[l]),'of',len(Q.R[l]),'largest deviation %.1e'%stat[l],'never:',miss if len(miss)<16 else '%d rows, not of class (1,2),(2,1): %s'%(len(miss),[m for m in miss if not {(1,2),(2,1)}&{m[0],*(m[0] if isinstance(m[0][0],tuple) else ())}]))
