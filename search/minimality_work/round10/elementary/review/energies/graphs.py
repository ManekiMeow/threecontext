"""collect adjacency matrices of formal configurations: bench generator (greedy maximal triangle-free graphs that only have pair types of the model), kept if they bring a new degree class or pair type.
usage: graphs.py OUT.npz SECONDS SEED [leaf]"""
import time,sys; t0=time.time(); from lines import *
out,T,seed=sys.argv[1],float(sys.argv[2]),int(sys.argv[3]); leaf=len(sys.argv)>4; G=bench=None
import bench as B
keep=[]; seen=set(); n=u=0; B._G['rnd'].seed(seed)
while time.time()-t0<T:
    n+=1; N=B._G['graph'](); a=np.array([[bool(N[i]>>j&1) for j in range(30)] for i in range(30)]); d=np.array([[a[i,10*c:10*c+10].sum() for c in range(3)] for i in range(30)]); o=[[d[i,c] for c in range(3) if c!=i//10] for i in range(30)]
    if min(map(min,o))<1 or leaf and min(map(min,o))!=1 or not allowed(a): continue
    u+=1; new=set(types(a))-seen
    if new: seen|=new; keep.append(a)
np.savez_compressed(out,a=np.array(keep)); C={tuple(int(x[i%10 if 0 else i,10*c:10*c+10].sum()) for c in q) for x in keep for i in range(30) for q in ([c for c in range(3) if c!=i//10],[c for c in range(3) if c!=i//10][::-1])}
print(out,'tried',n,'usable',u,'kept',len(keep),'types',len(seen),'classes',len(C),sorted(d for d in C if d<=d[::-1]))
