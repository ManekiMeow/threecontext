from check_forms import *
R=M.rows('E','projections.py:through_cell:265'); k=0; C=defaultdict(int); D=defaultdict(int)
for r in R:
    t=pairtype(r.loc['p']); auto=tuple((f,e) for f,e in symmetries(t) if rename(t,f,e)[0]==t); C[auto, rename(t,1,0)[0]==t]+=1; D[r.loc['idx']]+=1
    assert not E.reduce(r.form) and len(r.form)==2
    if rename(t,1,0)[0]!=t and k<3: k+=1; print(r.loc['p'],r.loc['rev'],r.loc['idx'],M.names(r.form))
print(dict(C)); print(dict(D))
