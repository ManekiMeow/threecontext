from own import *
W=Counter()
for n,a in enumerate(COV): W.update(set(classes_of(a)))
print(len(COV),sorted(W.items(),key=lambda x:x[1])[:16])
print(pick([(1,9)],3),pick([(5,5),(4,4)],3),pick([(2,8),(5,5)],3),pick([(1,3)],3),pick([(2,2),(5,5),(4,4),(3,3)],5))
