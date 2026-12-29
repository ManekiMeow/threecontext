"""attack S2, S3, S4a from the library of feasible pairs of tens (functions of fw.py)"""
import sys,time,json,glob,numpy as np
sys.path.insert(0,'.')
T=float(sys.argv[1]); seed=int(sys.argv[2])
src=open('fw.py').read().split("res={}; count=0")[0]; src=src.replace("seed=int(sys.argv[1]); T=float(sys.argv[2]); rng=np.random.default_rng(seed); t0=time.time()","")
rng=np.random.default_rng(seed); exec(src); t0=time.time()
LIB=[]
for f in sorted(glob.glob('lib_*.json')): LIB+=[(np.array([[bool(m>>j&1) for j in range(10)] for m in k]),v) for k,v in json.load(open(f))]
LIB.sort(key=lambda h:h[0].sum()+0.01*rng.random()); res={}; cnt=0; q=0; order=[]
lo=LIB[:14]; hi=LIB[14:]; order=[lo[i] for i in rng.permutation(len(lo))][:6]+[hi[i] for i in rng.permutation(len(hi))]
names=['d2','cos','Qup','Qlow','seven']
while time.time()-t0<T and q<len(order):
    H,v=order[q]; q+=1; R=two_red(H); _,_,y,_=R.margin(2e-5)
    for wh in names:
        if time.time()-t0>T: break
        a=attack(R,wh,y,its=8); cnt+=1
        if wh not in res or a>res[wh][0]: res[wh]=(round(float(a),6),int(H.sum()))
cl={'d2':'< -0.013889','cos':'< 0.9998','seven':'<= 7','Qup':'<= 0','Qlow':'<= 0'}
print('objectives',cnt,'graphs',q)
for k,v in res.items(): print(k,'claim',cl[k],'largest found, edges',v)
