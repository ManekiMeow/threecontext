"""Rows of the tested lines that had the value 0 in all my configurations: do they contain a pair type of the filtered list at all?"""
import glob,pickle,sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); from bench import *; from mytypes import names
M=Model(); L=names(True); f=lambda t:(t[1],t[0],t[2])
def closed(n):
    c,e,k=n; return n in L                                  # L contains all orientations
def edge(d,h): return ((0,1),((0,1),),((0,h[0]-1,0),(d[0]-1,0,0),(d[1],h[1],0)))
def types_of(n):
    if n==1: return None
    if isinstance(n[0],tuple) and len(n[0])==3: return n[0]
    if n[0]=='energy': return ((0,1),((0,1),),n[1])
    if n[:2] in (('d19','square'),('d19','half_product'),('four','edge4'),('four','marked_energy')): return edge(*n[2])
    if n[:2] in (('four','edge2'),('four','edge_comm')): return edge(n[2],n[3])
    return None
seen={}
for g in glob.glob('seen_*.pkl'):
    for l,v in pickle.load(open(g,'rb')).items(): k,file,n=l.split()[:3]; seen.setdefault((k,file+'.py',n),set()).update(v)
tot=Counter(); out=[]
for (k,l),n in sorted(M.lines().items(),key=lambda t:t[0][1]):
    q=(k,l.split(':')[0],l.split(':')[2])
    if q not in seen or l.startswith('elem.py:profile') or l.endswith('apply:71'): continue
    c=Counter()
    for r in M.rows(k,l):
        if r.index in seen[q]: c['met']+=1; continue
        F=[e for row in r.form for e in row] if k=='G' else [r.form]; T={types_of(x) for e in F for x in M.names(e)}-{None}
        c['in the list' if any(t in L for t in T) else 'only types outside the list' if T else 'only sums over classes']+=1
    tot+=c; out.append((l,dict(c)))
for l,c in out:
    if len(c)>1: print('%-42s %s'%(l,c))
print('sum',dict(tot))
