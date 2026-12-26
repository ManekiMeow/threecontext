"""round9/r2close: numerical check of the perturbation bounds used by r2_bb.cpp: for random box centres c, half-widths h and points
x in the box, ||W(x) - W(c)||_1 / 2 <= err for W = s ee^* + w e'e'^* (w = s, 0, -s) and W_B = P_B or ww^* - w'w'^*, with
err_W = h8+h9 (w = s), (h_t + S_t h_phi)/2 + h8+h9 (w = 0), h_t + S_t h_phi + sqrt2 (h8+h9) (w = -s);
err_B = h8+h9 (P_B), h_t' + sqrt2 (h8+h9) (reflection).  Reports the largest ratio (actual / bound) over all trials."""
import numpy as np
rng=np.random.default_rng(1)
def frame(b8,b9):
    u8=np.array([np.cos(b8),np.sin(b8),0,0],complex);u9=np.array([0,0,np.cos(b9),np.sin(b9)],complex)
    v8=np.array([np.cos(b8),-np.sin(b8),0,0],complex);v9=np.array([0,0,np.cos(b9),-np.sin(b9)],complex); return u8,u9,v8,v9
def Ws(x,s,w):
    b8,b9,t,tB,phi=x; u8,u9,v8,v9=frame(b8,b9); f=np.exp(1j*phi)
    top=np.cos(t/2)*u9+np.sin(t/2)*f*u8; bot=np.cos(t/2)*f*u8-np.sin(t/2)*u9
    W=s*np.outer(top,top.conj())+w*np.outer(bot,bot.conj())
    PB=np.outer(v8,v8.conj())+np.outer(v9,v9.conj()); wt=np.cos(tB/2)*v9+np.sin(tB/2)*v8; wb=np.cos(tB/2)*v8-np.sin(tB/2)*v9
    return W,PB,np.outer(wt,wt.conj())-np.outer(wb,wb.conj())
tn=lambda M:np.abs(np.linalg.eigvalsh((M+M.conj().T)/2)).sum()
worst={}
for trial in range(20000):
    scale=10**rng.uniform(-3,-0.3); h=rng.uniform(0,1,5)*scale
    c=np.array([rng.uniform(0,np.pi/4),rng.uniform(0,np.pi/4),rng.uniform(0,np.pi),rng.uniform(0,np.pi),rng.uniform(0,np.pi)])
    lo=c-h; hi=c+h; x=c+h*rng.uniform(-1,1,5)
    tl,th=lo[2],hi[2]; St=1 if tl<=np.pi/2<=th else max(abs(np.sin(tl)),abs(np.sin(th)))
    if tl<0 or th>np.pi: St=1
    s=rng.choice([1,-1])
    for w in (s,0,-s):
        Wx,PBx,RBx=Ws(x,s,w); Wc,PBc,RBc=Ws(c,s,w)
        eW=(h[0]+h[1]) if w==s else ((h[2]+St*h[4])/2+h[0]+h[1] if w==0 else h[2]+St*h[4]+np.sqrt(2)*(h[0]+h[1]))
        for nm,a,e in (("W(w=%s)"%("s" if w==s else ("0" if w==0 else "-s")),tn(Wx-Wc)/2,eW),):
            worst[nm]=max(worst.get(nm,0),a/e)
    worst["P_B"]=max(worst.get("P_B",0),tn(PBx-PBc)/2/(h[0]+h[1])); worst["W_B refl"]=max(worst.get("W_B refl",0),tn(RBx-RBc)/2/(h[3]+np.sqrt(2)*(h[0]+h[1])))
print("20000 random (centre, box, point): max ratio ||Delta||_1/2 / err :",{k:round(v,4) for k,v in worst.items()})
