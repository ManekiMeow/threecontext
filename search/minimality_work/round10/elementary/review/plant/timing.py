import sys,time; sys.path.insert(0,'..'); from bench import *
M=Model(); L=open('ok1.txt').read().split('\n')[:3]
for l in L:
    w=l.split(); N=[int(v,16) for v in w[1:]]; a=np.array([[bool(N[i]>>j&1) for j in range(30)] for i in range(30)]); t=time.time(); c=config(1,a=a); x=M.x(c); t1=time.time(); x=M.x(c,moments=True); print(w[0],'plain %.1fs with moments %.1fs'%(t1-t,time.time()-t1),'has type',any(M.ids.get((q,'r'))==int(w[0]) for q in types(a)),flush=True)
