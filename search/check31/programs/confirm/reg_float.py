"""independent floating-point evaluation of the reflection bound Q >= 27 for all 3- and 4-regular classes"""
import numpy as np, re
T='../tens/'
def load(f):
    out=[]
    for l in open(f):
        v=[int(x) for x in re.findall(r'\d+',l)]
        if len(v)>=10: out.append(v[:10])
    return np.array(out)
def Qval(R):
    H=((R[:,:,None]>>np.arange(10))&1).astype(float); S=1-2*H
    def side(M):
        w,V=np.linalg.eigh(M); r=np.einsum('nik,nk->ni',V**2,np.sqrt(np.clip(w,0,None))); return r.sum(1)-r.min(1)
    return side(S@S.transpose(0,2,1)/4)+side(S.transpose(0,2,1)@S/4),H
for name,f in (('4-regular',T+'reg4_all.txt'),('3-regular','../rows/floors/reg3_twins.txt')):
    try: R=load(f)
    except Exception as e: print(name,e); continue
    q,H=Qval(R); d=int(H[0].sum()/10); ok=(H.sum(1)==d).all() and (H.sum(2)==d).all(); s=np.sort(q)[::-1]
    print(name,len(R),'regular',ok,'Q>=27-1e-6:',int((q>27-1e-6).sum()),'next',s[int((q>27-1e-6).sum())],'top',s[:7].round(4)); print([R[i].tolist() for i in np.nonzero(q>27-1e-6)[0]])
