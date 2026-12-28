"""which rows of the part carry a multiplier in the two stored certificates (reading only)"""
import sys,json,gzip; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
from collections import defaultdict
M=Model(); MOD=('coupled.py','pencil.py','fastcancel.py','adjacent_mass.py')
idx={}
for (k,l),n in M.lines().items():
    for r in M.rows(k,l): idx[k,r.index]=l
for case in ('noleaf','leaf'):
    c=json.loads(gzip.decompress(open(f'/home/user/threecontext/search/minimality_work/round10/elementary/cert_{case}.json.gz','rb').read())); print(case,list(c.keys()))
    cnt=Counter()
    for name,k in (('equalities','E'),('nonnegative','I'),('factors','G')):
        for i,y in c[name].items():
            nz = any(any(x) for x in y) if k=='G' else y!=0
            if nz: cnt[k,idx.get((k,int(i)),'??')]+=1
    for (k,l),n in sorted(cnt.items(),key=lambda t:(t[0][1],t[0][0])):
        if l.split(':')[0] in MOD or l=='??': print('  ',k,l,n,'of',M.lines()[k,l] if l!='??' else '')
    if 'counting' in c: 
        cc=Counter()
        for n,k in (('equalities','E'),('nonnegative','I')):
            for i in c['counting'][n]: cc[k,idx[k,int(i)]]+=1
        print('   counting part uses',dict(cc))
