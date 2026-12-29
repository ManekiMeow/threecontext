import numpy as np, itertools, collections
z=np.load(__import__('pathlib').Path(__file__).resolve().parents[3]/'H33'/'H33.npz'); L=[str(x) for x in z['labels']]; A=np.asarray(z['adjacency']).astype(bool); G=np.abs(z['gram']); N=(G>1e-9)&~np.eye(33,dtype=bool); print('adjacency equals nonorthogonality',(A==N).all(),'or orthogonality',(A==(~N&~np.eye(33,dtype=bool))).all())
E=N if (A==(~N&~np.eye(33,dtype=bool))).all() or (A==N).all() else A; ctx=np.array(['ABC'.index(l[0]) for l in L]); C=collections.Counter()
for i,j in itertools.combinations(range(33),2):
    if ctx[i]==ctx[j]: assert not E[i,j]; C[('ABC'[ctx[i]],)+tuple(sorted(int((E[i]&E[j]&(ctx==y)).sum()) for y in range(3) if y!=ctx[i]))]+=1
print('edges',E.sum()//2,dict(C)); T=sum(1 for a,b,c in itertools.combinations(range(33),3) if E[a,b] and E[b,c] and E[a,c]); print('triangles',T)
D=np.array([[int((E[i]&(ctx==y)).sum()) for y in range(3) if y!=ctx[i]] for i in range(33)]); print(collections.Counter(('ABC'[ctx[i]],)+tuple(map(int,D[i])) for i in range(33)))
