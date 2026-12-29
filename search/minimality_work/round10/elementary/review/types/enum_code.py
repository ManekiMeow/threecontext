"""Runs only the enumeration of the pair types of the code under review (the loops of System.build with Elem.profile, nothing else of the model), then
verify.keep, and compares the names, the merging of names and the two lists with the own enumeration."""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *; import checkE,resource,importlib.util; from itertools import product
def load(path):          # a module of the same name exists in search/degree30
    sp=importlib.util.spec_from_file_location('verify_elementary',path); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
verify=load(ELEM+'/verify.py')
elem.where=lambda:('',)                                   # no tags: saves memory
from enumerate_types import every,orbit,flip,swap,leaf,degrees as deg
s=elem.Elem(); s.identify=lambda p,q:None; D=checkE.classes(); s.D=set(D); assert len(D)==44 and s.context_sizes==(10,10,10) and s.rename_contexts
asked=set()
for c,edges in [((0,0),()),((0,1),()),((0,1),((0,1),))]:
    for pair in product(D,repeat=2):
        sides=[dict(zip([a for a in range(3) if a!=c[i]],pair[i])) for i in (0,1)]; options=[]
        for a in range(3):
            l,r=[sides[i].get(a,0)-len(edges)*int(c[1-i]==a) for i in (0,1)]
            options.append([(l-m,r-m,m) for m in range(1 if edges else min(l,r)+1) if l+r-m<=s.context_sizes[a]-c.count(a)])
        for counts in product(*options): asked.add((c,edges,counts)); s.profile(c,edges,counts)
P={k:next(iter(p.r)) for k,p in s.pairs.items() if p.r}; print('names in the code',len(P),'variables',len(set(P.values())),'names asked for',len(asked))
mine=set(every(set())); print('own names (without strictness)',len(mine),'same set',mine==set(P))
grp={}
for k,v in P.items(): grp.setdefault(v,set()).add(k)
print('every variable belongs to exactly one orbit under exchange of roles and free names:',all(L==orbit(next(iter(L))) for L in grp.values()))
print('degrees() of the code agrees with mine:',all((p.degree(0),p.degree(1))==deg(k) for k,p in s.pairs.items() if p.r))
print('p.counts is the name:',all(p.counts==k[2] and p.colours==k[0] and p.edges==k[1] for k,p in s.pairs.items() if p.r))
T=set(every())
for case in ('leaf','noleaf'):
    K=verify.keep(s,case); J={P[q] for q in T if case=='leaf' or not leaf(q)}; print('verify.keep',case,len(K),'mine',len(J),'equal',K==J)
M=Model(); print('names of the stored model = first names in the code:',M.reps=={q[0] for q in s.ids if isinstance(q,tuple) and len(q)==2 and q[1]=='r'})
print(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB')
