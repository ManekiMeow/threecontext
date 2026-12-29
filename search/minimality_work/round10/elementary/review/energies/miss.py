import expected as EX; from expected import *
miss=pickle.load(open('missing.pkl','rb')); C=Counter(); print('edges'); print(sorted(degrees(t) for t in miss if t[1])); print('same'); print(sorted(degrees(t)+((t[2][1][2],t[2][2][2]),) for t in miss if t[0][1]==0))
a=np.load('cov.npz')['a']; cls=Counter()
for x in a:
    D=[[int(x[i,10*c:10*c+10].sum()) for c in range(3) if c!=i//10] for i in range(30)]
    for d in {tuple(d) for d in D}|{tuple(d[::-1]) for d in D}: cls[d]+=1
print('classes met',len(cls),'of 44; missing',[d for d in CLS if d not in cls]); print({d:cls[d] for d in CLS if d<=rev(d)})
