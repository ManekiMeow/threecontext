"""Averaged model restricted to convex combinations of given graphs."""
import sys; from solve2 import *
def reduce_mix(d,graphs):
    P=d['pairs']; K=len(graphs); base=10**7; val={}; lin=defaultdict(dict); miss=0
    for g,E in enumerate(graphs):
        for k,x in frequencies(E).items():
            r=P.get(k,({},))[0]
            if not r: miss+=1; continue
            (i,c),=r.items(); lin[i][base+g]=float(x)/c
    inv={i:k for k,i in d['ids'].items()}; prof=lambda key:isinstance(key[0],tuple) and len(key[0])==3 and isinstance(key[0][0],tuple)
    present={inv[i][0] for i in lin if prof(inv[i])}
    for k,i in d['ids'].items():
        if prof(k) and k[0] not in present: val[i]=0.
    val.pop(0,None)
    def sub(row):
        o={}
        for i,c in row.items():
            if not c: continue
            if i in lin:
                for j,w in lin[i].items(): o[j]=o.get(j,0)+c*w
            elif i in val:
                if val[i]: o[0]=o.get(0,0)+c*val[i]
            else: o[i]=o.get(i,0)+c
        return {i:c for i,c in o.items() if abs(c)>1e-13}
    # homogeneous: a variable occurring alone in an equation is zero
    eq=[sub(r) for r in d['eq']]+[{**{base+g:1. for g in range(K)},0:-1.}]
    changed=True
    while changed:
        changed=False; new=[]
        for r in eq:
            u=[i for i in r if i]
            if len(u)==1 and u[0]<base and not r.get(0): val[u[0]]=0.; changed=True
            elif u: new.append(r)
        if changed: eq=[sub(r) for r in new]
    eq=[r for r in eq if any(i for i in r)]; pos=[{base+g:1.} for g in range(K)]; viol=[]
    for r in d['pos']:
        r=sub(r); u=[i for i in r if i]
        if u: pos.append(r)
        elif r.get(0,0)<-1e-9: viol.append(r[0])
    blocks=[]; seen=set()
    for b in d['blocks']:
        B=[[sub(x) for x in row] for row in b]; keep=[i for i in range(len(B)) if any(B[i][j] for j in range(len(B)))]
        if not keep: continue
        B=[[B[i][j] for j in keep] for i in keep]; key=str(B)
        if key in seen: continue
        seen.add(key); (pos.append(B[0][0]) if len(B)==1 else blocks.append(B))
    return eq,pos,blocks,miss,viol,base
def run_mix(kind,graphs,label,iters=120,verbose=False):
    d=pickle.load(open(S+'single/'+kind+'.pkl','rb')); t=time.time(); eq,pos,blocks,miss,viol,base=reduce_mix(d,graphs)
    keep=select_equations([{(-1 if i==0 else i):c for i,c in r.items()} for r in eq]); eq=[eq[i] for i in keep]
    r,info,x=conic(eq,pos,blocks,iters,verbose); w=[round(x.get(base+g,0),3) for g in range(len(graphs))]
    print(label,kind,'vars',info['vars'],'eq',len(eq),'pos',len(pos),'blocks',len(blocks),'forbidden',miss,'| shift %.3e'%r.x[-1],r.status,'res %.0e %.0e'%(r.r_prim,r.r_dual),'it',r.iterations,'%.0fs'%(time.time()-t),'weights',w,flush=True)
    return r,x
if __name__=='__main__':
    kind=sys.argv[1]; G=json.load(open(S+'single/good.json')); G=[g for g in G if g[3]<=15]; seen=set(); H=[]
    for g in G:
        k=(g[1],g[2],g[3],g[4])
        if k in seen: continue
        seen.add(k); H.append(g)
    if sys.argv[2]=='list':
        for i,g in enumerate(H[:40]): print(i,g[:5])
    elif sys.argv[2]=='single':
        for i in map(int,sys.argv[3].split(',')): run_mix(kind,[[set(x) for x in H[i][5]]],f'graph {i} classes {H[i][1]} theta {H[i][4]}')
    else:
        idx=list(map(int,sys.argv[3].split(','))); run_mix(kind,[[set(x) for x in H[i][5]] for i in idx],'mixture of '+sys.argv[3])
