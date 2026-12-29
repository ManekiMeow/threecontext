"""how many rows of the part "base" occur in the two certificates"""
import json,gzip,sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
M=Model(); L=[l for l in M.lines() if l[1].startswith(('model.py','projections.py','twice_split'))]
for case in ('noleaf','leaf'):
    c=json.loads(gzip.decompress(open(ELEM+'/cert_%s.json.gz'%case,'rb').read())); print(case,{k:len(v) for k,v in c.items()}); u={'E':{int(i) for i,y in c['equalities'].items() if y},'I':{int(i) for i,y in c['nonnegative'].items() if y},'G':{int(i) for i in c['factors']}}
    for l in sorted(L): print('  %-40s %6d of %6d used'%(l[0]+' '+l[1],sum(r.index in u[l[0]] for r in M.rows(*l)),M.lines()[l]))
