"""class rows (t_class, t_eq), second projections (t_twice), pair charge (t_pair) on a greedy choice of graphs that contain all 42 classes that occur, each class at least twice"""
from own import *; import time, t_class, t_eq, t_twice, t_pair
t0=time.time(); need=Counter(); S=[set(classes_of(a)) for a in COV]; ALL=set().union(*S); pick_=[]
while any(need[c]<2 for c in ALL):
    k=max((q for q in range(len(COV)) if q not in pick_),key=lambda q:sum(need[c]<2 for c in S[q])); pick_.append(k); need.update(S[k])
print('graphs',pick_,'classes',len(ALL)); M=Model(); R=Report()
for n in pick_:
    if time.time()-t0>85: print('stopped before graph',n); break
    t_class.run2(n,M,R,100+n); t_eq.run4(n,M,R,100+n); t_twice.run(n,M,R,100+n); t_pair.run(n,M,R,100+n)
print('%.0fs'%(time.time()-t0)); R.show()
