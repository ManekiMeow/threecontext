import sys; from gen import *
rnd=random.Random(5); t=time.time(); R=Counter(); n=0
while time.time()-t<40:
    d=rnd.choice([(1,2),(1,3),(1,4),(1,7),(3,7),(2,3),(3,4)]); n+=1
    A=make(rnd,*d)
    if A is None: R['none',d]+=1; continue
    deg=[[int(A[i,10*c:10*c+10].sum()) for c in range(3) if c!=i//10] for i in range(30)]
    if min(map(min,deg))<1: R['deg0',d]+=1; continue
    bad=[]
    for k in types(A):
        c,edge,nn=k
        if not c[1] and any(z[0]==z[1]==0 for z in nn[1:]): bad.append('twins'); continue
        dd,e=[tuple(z[i]+z[2]+int(bool(edge) and c[1-i]==t) for t,z in enumerate(nn) if c[i]!=t) for i in (0,1)]
        if not elem.Elem.possible(None,c,edge,nn,dd,e): bad.append('impossible %s %s'%(c,bool(edge)))
        if max(sum(dd),sum(e))>10: bad.append('sum')
        if max(dd)<2 or max(e)<2: bad.append('11')
    R[tuple(sorted(set(bad))),d]+=1
print(n); 
for k,v in sorted(R.items(),key=str): print(k,v)
