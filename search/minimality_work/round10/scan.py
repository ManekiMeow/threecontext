import sys,os,pickle; from single import *; sys.path.insert(0,S+'ten'); from lib import theta
P=pickle.load(open('none.pkl','rb'))['pairs']
os.chdir(S+'astra2/search'); sys.path.insert(0,'.'); import ten_row_bound as tb
L=[]
for src,(c,nm,ed) in enumerate(tb.supports()):
    E=[set() for _ in range(30)]
    for i,j in ed: E[i].add(j); E[j].add(i)
    L.append((nm,E))
for l in ('margin_2_2','margin_3_2','margin_1_2','margin_3_1'): L.append((l,load(S+l+'.json')))
for i in range(28): L.append((f'escape{i}',load(S+f'ten/hard_known.txt:{i}')))
out=[]
for nm,E in L:
    E=maximal(E)
    if min(len([w for w in E[v] if w//10==x]) for v in range(30) for x in range(3) if x!=v//10)<1: continue
    f=frequencies(E); miss=sum(1 for k in f if k not in P or not P[k][0]); vs=len({next(iter(P[k][0])) for k in f if k in P and P[k][0]})
    out.append((miss,vs,nm,sum(map(len,E))//2,E))
print(len(L),'supports;','without forbidden profiles:',sum(1 for o in out if o[0]==0))
good=sorted([o for o in out if o[0]==0],key=lambda o:o[1]); res=[]
for m,vs,nm,e,E in good:
    low=len({v for v in range(30) for x in range(3) if x!=v//10 and len([w for w in E[v] if w//10==x])<=2}); th=theta(E,30); res.append((nm,vs,e,low,round(th,4),[sorted(x) for x in E])); print(nm[:20],'profile classes',vs,'edges',e,'low events',low,'theta %.4f'%th)
json.dump(res,open(S+'single/good.json','w'))
if len(good)<8:
    print('nearly allowed:'); [print(o[2][:20],'forbidden',o[0],'classes',o[1],'edges',o[3]) for o in sorted(out,key=lambda o:(o[0],o[1]))[len(good):len(good)+12]]
