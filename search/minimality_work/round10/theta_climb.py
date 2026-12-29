"""Local search for a large Lovasz number, started from very regular graphs; moves follow the dual multipliers. usage: theta_climb.py SEED SECS TOP"""
from theta_pool import *; import random,math
def solve(k):
    E=[(i,j) for j in range(30) for i in range(j) if i//10!=j//10 and k[i][j//10]>>(j%10)&1]; m=30+len(E); q=np.zeros(m); q[:30]=-1; q[30:]=-2
    r=[0]*30+[1+pos[i,i] for i in range(30)]+[1+pos[e] for e in E]; c=list(range(30))+list(range(30))+list(range(30,m)); v=[1.]*30+[-1.]*30+[-R2]*len(E); A=sparse.csc_matrix((v,(r,c)),shape=(1+n,m)); b=np.zeros(1+n); b[0]=1
    st=clarabel.DefaultSettings(); st.verbose=False; st.max_threads=1; st.tol_gap_abs=st.tol_gap_rel=1e-6; s=clarabel.DefaultSolver(sparse.csc_matrix((m,m)),q,A,b,[clarabel.ZeroConeT(1),clarabel.PSDTriangleConeT(30)],st).solve(); x=dict(zip(E,s.x[30:])); z=s.z[1:]; return -s.obj_val,np.array(s.x[:30]),x,{(i,j):abs(z[pos[i,j]])/R2 for j in range(30) for i in range(j) if i//10!=j//10}
def adj(k): return [k[v][0]|k[v][1]<<10|k[v][2]<<20 for v in range(30)]
def key(a): return tuple((x&1023,x>>10&1023,x>>20&1023) for x in a)
def move(k,x,y,rnd):
    a=adj(k); c=[(i,j) for j in range(30) for i in range(j) if i//10!=j//10 and not a[i]>>j&1]; w=[y[e]**rnd.choice((1,2,3))+1e-9 for e in c]
    for i,j in rnd.choices(c,w,k=1+(rnd.random()<.35)):
        if a[i]>>j&1: continue
        t=a[i]&a[j]
        while t:
            l=(t&-t).bit_length()-1; t&=t-1; u,v=x.get((min(i,l),max(i,l)),0),x.get((min(j,l),max(j,l)),0); s=i if (u<v)==(rnd.random()<.85) else j; a[s]&=~(1<<l); a[l]&=~(1<<s)
        a[i]|=1<<j; a[j]|=1<<i
    if rnd.random()<.2: # drop one weak edge as well
        e=min(rnd.sample(sorted(x),6),key=lambda e:x[e]); a[e[0]]&=~(1<<e[1]); a[e[1]]&=~(1<<e[0])
    for i,j in sorted(c+sorted(x),key=lambda e:-(y[e]*(.5+rnd.random()) if e not in x else x[e]*rnd.random())):
        if not a[i]>>j&1 and not a[i]&a[j]: a[i]|=1<<j; a[j]|=1<<i
    return key(a)
if __name__=='__main__':
    seed,secs,top=int(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]); rnd=random.Random(seed); R=pickle.load(open('theta_0.pkl','rb'))+pickle.load(open('theta_1.pkl','rb')); R.sort(key=lambda t:-t[0]); bc=int.bit_count
    irr=lambda k:sum(1 for v in range(30) for w in range(v+1,v//10*10+10) for b in [[bc(k[v][X]&k[w][X]) for X in range(3)]] if max(b)>1 or sum(b)==0)
    S=[k for t,k,e in R[1:top]]+[k for t,k,e in sorted(R,key=lambda t:(irr(t[1]),-t[0]))[:top]]; t0=time.time(); best=0; seen=set(); allb=[]
    while time.time()-t0<secs:
        k=rnd.choice(S); th,p,x,y=solve(k); T=.004*10**(-rnd.random()); s0=th; loc=(th,k); stall=0
        while stall<150 and time.time()-t0<secs:
            h=move(k,x,y,rnd); stall+=1
            if h==k or h in seen and rnd.random()<.7: continue
            seen.add(h); q=solve(h)
            if q[0]>=th or rnd.random()<math.exp((q[0]-th)/T): k=h; th,p,x,y=q
            if q[0]>loc[0]+1e-6: loc=(q[0],h); stall=0
        allb.append(loc); allb=sorted(allb,key=lambda t:-t[0])[:60]; pickle.dump(allb,open(f'climb_{seed}.pkl','wb'))
        if loc[0]>best: best=loc[0]
        print(f'{time.time()-t0:.0f}s start {s0:.4f} end {loc[0]:.5f} edges {len([1 for v in range(30) for X in range(3) for j in range(10) if loc[1][v][X]>>j&1])//2} irregular {irr(loc[1])} best {best:.5f} scored {len(seen)}',flush=True)
