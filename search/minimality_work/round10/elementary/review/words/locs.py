import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
M=Model()
for k,l in (('G','edge_commutator.py:build:68'),('G','edge_commutator.py:build:107'),('G','edge_commutator.py:build:120'),('G','edge_commutator.py:build:134'),('E','edge_commutator.py:build:83'),('E','edge_commutator.py:build:84'),('E','edge_commutator.py:build:139'),('E','rootwords.py:root:169'),('E','rootwords.py:root:176'),('I','rootwords.py:root:163'),('G','rootwords.py:matrix:136'),('G','rootwords.py:pairs:219'),('E','rootwords.py:link:238'),('E','rootwords.py:build:195')):
    R=M.rows(k,l); print('=====',k,l,len(R))
    for r in R[:7]: print(r.index,len(r.form) if k=='G' else '',{a:b for a,b in r.loc.items() if a not in('dim','case','max_size')})
print('=== first equations by name')
for l in ('edge_commutator.py:build:83',):
    for r in M.rows('E',l)[3:6]: print(r.loc['d'],M.names(r.form))
for r in M.rows('E','edge_commutator.py:build:139'): print(len(r.form),list(M.names(r.form).items())[:12])
for r in M.rows('E','rootwords.py:root:169')[:2]: print(r.loc['d'],r.loc['side'],M.names(r.form))
for r in M.rows('E','rootwords.py:build:195'): print(r.loc['name'],r.loc['u'],len(r.form),list(M.names(r.form).items())[:3])
