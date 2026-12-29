"""The table of REPORT.md, section 7: union of the runs of compare.py.   usage: table.py RUN.pkl [RUN.pkl ...]"""
import sys,pickle; from collections import Counter
runs=[(f,pickle.load(open(f,'rb'))) for f in sys.argv[1:]]; keys=sorted(set().union(*(d['stat'] for f,d in runs)),key=lambda k:(['swapped.py','swapped_twice.py','pathcov.py','wedges.py'].index(k[1].split(':')[0]),int(k[1].split(':')[2]),k[0]))
print('runs:'); [print('  %-18s %4d graphs %s'%(f.split('/')[-1],len(d['graphs']),dict(d['kinds']))) for f,d in runs]
print('| line | rows | met with a nonzero value | largest relative deviation | deviating rows |\n|---|---|---|---|---|'); tot=Counter()
for k in keys:
    s=[d['stat'][k] for f,d in runs if k in d['stat']]; met=set().union(*(x['met'] for x in s)); r=s[0]['rows']; tot['rows']+=r; tot['met']+=len(met); tot['bad']+=sum(x['bad'] for x in s); tot['dev']=max(tot['dev'],max(x['dev'] for x in s))
    print('| %s %s | %d | %d | %.0e | %d |'%(k[0],k[1].replace('apply:',''),r,len(met),max(x['dev'] for x in s),sum(x['bad'] for x in s)))
print('| all | %d | %d | %.0e | %d |'%(tot['rows'],tot['met'],tot['dev'],tot['bad']))
