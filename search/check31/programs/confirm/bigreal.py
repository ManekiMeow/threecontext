"""Find a generic positive realization (interior point) with sizes (10,12,14)-like, continuing from the graph found by fullatt.py; save the graph with the largest margin."""
import sys,time,json,numpy as np
src=open('fullatt.py').read().split("masks=lambda")[0].replace("seed=int(sys.argv[1]); T=float(sys.argv[2]); mode=sys.argv[3]; rng=np.random.default_rng(seed); t0=time.time()","")
seed=int(sys.argv[1]); T=float(sys.argv[2]); rng=np.random.default_rng(seed); t0=time.time(); exec(src)
g=[1290954752,9815870464,36801119232,22031174656,19497504768,13188501504,36016689152,38869164032,18591424512,11342782464,100663310,36809211915,83886192,50332545,805306515,671088932,402653768,6442451267,5368709652,3221225640,51539608099,42949673241,28202500289,25769803973,4206606,11376,6017,98451,4278564,49736,786755,4852244,393384,14680610,13631768,3147972]
n=36; sizes=(10,14,12); A=np.array([[bool(m>>j&1) for j in range(n)] for m in g]); ctx=ctxof(sizes); assert (A==A.T).all() and maximal(A,ctx)
v0=full_red(sizes,A).margin(1e-6)[0]
b,k,tr=anneal(A,sizes,1,0,True,t0+T,0.00005,100000,tol=5e-6); d=degs(b[1],ctx)
print('start',v0,'best',b[0],'evaluations',k,'degrees min',d.min(0),'max',d.max(0))
json.dump(dict(sizes=sizes,margin=float(b[0]),adj=[int(sum(1<<int(j) for j in np.nonzero(r)[0])) for r in b[1]]),open('big_%d.json'%seed,'w'))
