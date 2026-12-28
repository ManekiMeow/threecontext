"""combines the results of all runs of witness.py (files seen_*.pkl) into the table of REPORT.md"""
import os,pickle,glob; os.chdir(os.path.dirname(os.path.abspath(__file__))); from collections import Counter
n=leaf=0; err=Counter(); big=Counter(); seen={}; rows={}; cl=Counter(); fail=[]; runs=[]
for f in sorted(glob.glob('seen_*.pkl')):
    d=pickle.load(open(f,'rb'))
    if not isinstance(d,dict): continue
    runs.append((f,d['n'],d['leaf'])); n+=d['n']; leaf+=d['leaf']; rows=d['rows']; fail+=d['fail']; cl.update(d['classes'])
    for k,v in d['err'].items(): err[k]=max(err[k],v)
    for k,v in d['big'].items(): big[k]=max(big[k],v)
    for k,v in d['seen'].items(): seen.setdefault(k,set()).update(v)
print(runs); print('configurations',n,'with a leaf',leaf,'failures',len(fail),'classes',len(cl),'rows',sum(rows.values()))
print('| line | rows | nonzero | largest value | largest deviation |\n|---|---|---|---|---|')
for k in sorted(rows,key=lambda k:(k[1].split(':')[0],int(k[1].split(':')[2]),k[0])):
    h=k+('halves',); print('| %s %s | %d | %d | %.3g | %.0e |'%(k[0],k[1].replace(':apply:',' ').replace(':build_degree:',' '),rows[k],len(seen.get(k,())),big[h] if h in big else big[k],max(err[k],err.get(h,0))))
