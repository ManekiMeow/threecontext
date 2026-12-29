"""which rows of this part are used by the two certificates (only for information; the check of the certificates is another part)"""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *; import json,gzip
M=Model(); L=[l for l in sorted(M.lines()) if 'edge_comm' in l[1] or 'rootwords' in l[1]]
for case in ('noleaf','leaf'):
    c=json.loads(gzip.decompress(open(ELEM+'/cert_%s.json.gz'%case,'rb').read())); print(case,{k:(len(v) if hasattr(v,'__len__') else v) for k,v in c.items()})
    T=dict(E=c['equalities'],I=c['nonnegative'],G=c['factors'])
    for k,l in L:
        R=M.rows(k,l); u=[r for r in R if str(r.index) in T[k]]; s=''
        if k=='G': s=dict(Counter(len(r.form) for r in u))
        print('  ',k,l,'rows',len(R),'used',len(u),s)
    if case=='leaf' or 1:
        for r in M.rows('G','rootwords.py:matrix:136'):
            if len(r.form)==7 and str(r.index) in T['G']:
                F=T['G'][str(r.index)]; big=max(abs(x) for row in F for x in row); print('      7x7 block with 41/20, class',r.loc['d'],'largest entry of the factor',big)
