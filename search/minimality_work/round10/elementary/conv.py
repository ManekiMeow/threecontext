"""multipliers of the original rows from the raw output of run.py. usage: conv.py MODEL PROBLEM.pkl RAW.npz OUT.npz"""
import sys; from red import *
name,prob,raw,out=sys.argv[1:5]; m=load(name); d=pickle.load(open(prob,'rb')); z=np.load(raw)['z']; ne,npz,q,dv,se,sp,nf=[d[k] for k in('ne','npz','q','dv','se','sp','nf')]; a=len(ne); z=np.concatenate([z[:a],z[a+nf:]])
ye=np.zeros(m.E.shape[0]); ye[ne]=-z[:a]/se; yp=np.zeros(m.P.shape[0]); yp[npz]=z[a:a+len(npz)]/sp; yb=np.zeros(m.B.shape[0]); yb[q]=z[a+len(npz):]/np.where(m.diag[q],1.,2**.5)/dv
r=leftover(m,ye,yp,yb); al=~d['zero']; al[0]=False; print('constant %.4e, leftover relative to it on the kept variables: max %.2e sum %.2e'%(r[0],abs(r[al]).max()/abs(r[0]),abs(r[al]).sum()/abs(r[0])),'lowest multiplier %.1e'%yp.min()); np.savez(out,ye=ye,yp=yp,yb=yb,act=d['act'],shift=np.load(raw)['shift'])
