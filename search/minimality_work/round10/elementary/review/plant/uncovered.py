import sys; sys.argv=['x','none','0','0','0']+sys.argv[1:]; src=open('cover_eval.py').read().split('need=set()')[0]; exec(src)
seen=set().union(*A.values())
for f in __import__('glob').glob('../cov_*.pkl'): seen|=pickle.load(open(f,'rb'))[0]
inv={}
for q,r in NUM.items(): inv.setdefault(r,q)
L=sorted(allow-seen); print('covered',len(seen&allow),'missing',len(L),file=sys.stderr); C=Counter()
for r in L: q=inv[r]; C[q[0][1],bool(q[1])]+=1; print(r,q[0][1],int(bool(q[1])),*[x for z in q[2] for x in z])
print(dict(C),file=sys.stderr)
