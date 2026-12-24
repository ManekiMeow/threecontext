import os; os.environ["OMP_NUM_THREADS"]="1"
import json, numpy as np, itertools, networkx as nx
d=json.load(open('/home/user/threecontext/search/best30_support.json'))
E=d['edges']; n=1+max(max(e) for e in E)
A=np.zeros((n,n),int)
for u,v in E: A[u,v]=A[v,u]=1
print("n",n,"edges",len(E), "deg", np.bincount(A.sum(1)))
# contexts: guess 0-9, 10-19, 20-29
ctx=[list(range(0,10)),list(range(10,20)),list(range(20,30))]
for X in ctx:
    print("within-context edges", A[np.ix_(X,X)].sum())
# triangle check
print("triangles", np.trace(np.linalg.matrix_power(A,3))//6)
unc=0
for k in range(3):
    l,m=[t for t in range(3) if t!=k]
    X,Yl,Zm=ctx[k],ctx[l],ctx[m]
    P3=A[np.ix_(X,Yl)]@A[np.ix_(Yl,Zm)]@A[np.ix_(Zm,X)]
    P3=P3+P3.T
    for i,j in itertools.combinations(range(10),2):
        if P3[i,j]==0: unc+=1; print("uncoupled pair in context",k,":",X[i],X[j])
print("uncoupled pairs:",unc)
