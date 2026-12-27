"""Nonlinear spectral claims: ranges of the eigenvalues, majorization, Theorem 3.48bm, pair spread and commutator bounds."""
import sys; from advh import *
def eig(fun):
    """objective from eigenvalues: fun(s)->(value, dvalue/ds)"""
    def obj(v,G,info):
        val,ds=fun(info['s']); V=info['V']; D=(V*(2*ds))@V.conj().T; return val,[D,D,D]
    return obj
def unit(k,n=18): e=np.zeros(n); e[k]=1; return e
T={}
T['11/10 - largest eigenvalue']=eig(lambda s:(1.1-s[-1],-unit(17)))
T['3/2 + smallest eigenvalue']=eig(lambda s:(1.5+s[0],unit(0)))
T['2 + two smallest']=eig(lambda s:(2+s[0]+s[1],unit(0)+unit(1)))
def bm(s): v,u=s[-1],-s[0]; w=u-v; return 4-3*v-u-7/12*w*w, unit(17)*(-3+7/6*w)-unit(0)*(-1-7/6*w)
T['4-3v-u-(7/12)(u-v)^2']=eig(bm)
def bm2(s): v,u=s[-1],-s[0]; w=v-u; return 4-3*v-u-(20/32)*w*w+(3/32)*w**3, unit(17)*(-3-40/32*w+9/32*w*w)-unit(0)*(-1+40/32*w-9/32*w*w)
T['3.48bm with the cubic term']=eig(bm2)
def left(s): v,u=s[-1],-s[0]; return 6-3*v*v-3*u*u-v**3+u**3, unit(17)*(-6*v-3*v*v)-unit(0)*(-6*u+3*u*u)
T['cost left after two positions']=eig(left)
for y in (0.,.05,.1,.2,.3,.4,.6,.8):
    T[f'majorization + at {y}']=eig(lambda s,y=y:((np.maximum(s-y,0)).sum()-np.maximum(-s-3*y,0).sum(), (s>y)*1.+(-s>3*y)*1.))
    T[f'majorization - at {y}']=eig(lambda s,y=y:((np.maximum(-s-y,0)).sum()-np.maximum(s-3*y,0).sum(), (-s>y)*(-1.)+(s>3*y)*(-1.)))
def spread(v,G,info):    # note 106 (1): r(T-2q) - |T-1/2| for the pair 0,1
    P=info['P']; E=info['E']; U,k,Wh=np.linalg.svd(P[0]@P[1]); U,k,Wh=U[:,:9],k[:9],Wh[:9]; t=v['T']; q=((k-.5)**2).sum(); r=k[0]-k[8]; sg=np.sign(t-.5)
    val=r*(t-2*q)-abs(t-.5); dk=-4*r*(k-.5); dk[0]+=t-2*q; dk[8]-=t-2*q; W=(U*dk)@Wh; g=[H(P[1]@W.conj().T),H(W.conj().T@P[0]),0]
    return val,[g[i]+(r-sg)*G['T'][i] for i in range(3)]
T['note 106: r(T-2q)-|T-1/2|']=spread
def comm(v,G,info):    # note 108: O_P - x/2 - h^3/(1-2h), P opposite to the pair, for x>=0 (constraint by penalty)
    P=info['P']; E=info['E']; U,k,Wh=np.linalg.svd(P[0]@P[1]); U,k,Wh=U[:,:9],k[:9],Wh[:9]; t=v['T']; x=t-.5; q=((k-.5)**2).sum(); h=t/2-q; p=P[2]; E2=E@E
    O=np.trace(p@E2).real-np.trace(p@E@p@E).real; ph=(3*h*h*(1-2*h)+2*h**3)/(1-2*h)**2; pen=20*min(x,0)**2; val=O-x/2-h**3/(1-2*h)+pen
    W=(U*(2*ph*(k-.5)))@Wh; g=[H(P[1]@W.conj().T),H(W.conj().T@P[0]),0]; gE=p@E+E@p-2*p@E@p; g3=E2-2*E@p@E; c=-.5-ph/2+40*min(x,0)
    return val,[g[i]+gE+(g3 if i==2 else 0)+c*G['T'][i] for i in range(3)]
T['note 108: O_P-x/2-h^3/(1-2h), x>=0']=comm
T['3.48m: O + tr E^3 >= 0']=lambda v,G,info:(v['O']+(info['lam']**3).sum(),[G['O'][j]+(info['V']*(3*info['lam']**2))@info['V'].conj().T for j in range(3)])
if __name__=='__main__':
    part,parts,secs=map(int,sys.argv[1:4]); names=[k for k in T if '7/12' in k or 'cubic' in k]; rng=np.random.default_rng(5+part); best={k:(9e9,None) for k in names}; t0=time.time(); n=0
    if part==0:
        X=start(rng,.3); Z=rng.normal(size=X.shape)+1j*rng.normal(size=X.shape); e=1e-6
        for k in names:
            v,G,c,Gc,back,i=prim(X,0); f=lambda Y:T[k](*[prim(Y,0)[q] for q in (0,1,5)])[0]; g=back(T[k](v,G,i)[1]); a,b=(f(X+e*Z)-f(X-e*Z))/2/e,(g.conj()*Z).real.sum()
            if abs(a-b)>1e-4*(1+abs(a)): print('GRADIENT?',k,a,b)
    while time.time()-t0<secs:
        for k in names[part::parts]:
            val,cv,v,info,Y=attack(T[k],rng,rng.uniform(.05,.35),cplx=bool(rng.integers(2))); n+=1
            if cv<1e-5 and val<best[k][0]: best[k]=(val,(v['T']+19.5,2*info['lam'].max(),-2*info['lam'].min(),cv))
            if time.time()-t0>secs: break
    print('attacks',n)
    for k in names[part::parts]: print('%-42s min %.6f'%(k,best[k][0]),'Q,v,u,err',None if best[k][1] is None else tuple(round(float(x),5) for x in best[k][1]))
