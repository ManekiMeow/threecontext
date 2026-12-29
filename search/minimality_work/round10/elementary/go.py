"""one reduced solve. usage: go.py MODEL ACTIVE.txt OUT THREADS [drop=..]"""
import sys; from red import *
name,act,out,thr=sys.argv[1:5]; o=dict(a.split('=') for a in sys.argv[5:]); m=load(name); A=[int(x) for x in open(act).read().split()]; s,ye,yp,yb,x,zero=master(m,A,int(thr),tuple(o.get('drop','').split(',')) if o.get('drop') else ()); np.savez(out,ye=ye,yp=yp,yb=yb,x=x,act=np.array(A),shift=s); r=leftover(m,ye,yp,yb); print('constant %.3e largest leftover on kept variables %.2e'%(r[0],abs(r[~zero][1:]).max()))
