"""Termwise form of the inequalities: every root or pair expression is written as a sum of squares and of terms that are nonnegative by a named fact.
The identities are algebraic, so they are tested pointwise on formal configurations (where the squares themselves may be negative because the Gram matrix is not positive).
usage: sos.py k0-k1 [graphs file of the bench]"""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review/angles')
from bench import *
from witness import Direct
lo,hi=map(int,sys.argv[1].split('-')); f=sys.argv[2] if len(sys.argv)>2 else 'graphs2.txt'; dev=Counter(); n=Counter(); low={}
def chk(name,a,b): dev[name]=max(dev[name],abs(a-b)/(1+abs(a))); n[name]+=1
def pos(name,v): low[name]=min(low.get(name,1e9),v)
for k in range(lo,hi+1):
    try: c=config(k,file=f)
    except AssertionError: continue
    D=Direct(c); ip=D.ip; sq=lambda v:np.real(ip(v,v)); p=D.p; F=D.F
    for R in D.roots:
        g,u,v,psi=R['g'],R['u'],R['v'],D.psi; NBs=np.zeros(30,complex); NBs[R['NB']]=1; NCs=np.zeros(30,complex); NCs[R['NC']]=1; h=g-u-v
        # coupled 65: 1-qB-qC=|g-P_B g-P_C g|^2 (P_B g and P_C g are orthogonal: no triangle)
        chk('1-qB-qC = |g-P_Bg-P_Cg|^2',1-R['qB']-R['qC'],sq(h)); chk('P_Bg orthogonal to P_Cg',abs(ip(u,v)),0)
        # adjacent_mass 62: Lagrange identity for (sqrt p_y),(<g_y|g>) over y in N
        for N,q,m in ((R['NB'],R['qB'],R['mB']),(R['NC'],R['qC'],R['mC'])):
            a=np.sqrt(p[N]); b=np.array([F[y,R['i']]/np.sqrt(p[y]*p[R['i']]) for y in N]); chk('mq-t = 10 sum|a_y b_z-a_z b_y|^2',m*q-R['t'],10*sum(abs(a[y]*b[z]-a[z]*b[y])**2 for y in range(len(N)) for z in range(y))); chk('sum a_y b_y = sqrt p',abs(a@b-np.sqrt(R['p'])),0)
        r=psi-NBs-NCs; chk('<g-u-v|psi-N_B-N_C> = -sqrt p',abs(ip(h,r)+np.sqrt(R['p'])),0); chk('10|psi-N_B-N_C|^2 = 10-mB-mC',10*sq(r),10-R['mB']-R['mC'])
        # pencil 94: P_C P_B g is orthogonal to the neighbours of i in C
        chk('P_CP_Bg orthogonal to N_C(i)',max(abs(ip(D.c.I[y],R['Pu'])) for y in R['NC']),0); chk('<P_CP_Bg|psi> = sqrt p',abs(ip(R['Pu'],psi)-np.sqrt(R['p'])),0)
        for d,m in ((R['d'][0],R['mB']),(R['d'][1],R['mC'])): pos('10d-9m',10*d-9*m); pos('9m-10(d-1)',9*m-10*(d-1))
    for P in D.pairs:
        i,j=P['i'],P['j']
        if P['dest']==0: pos('9(p_i+p_j)-1, two events of a context',9*(p[i]+p[j])-1)
        if P['edge']: continue
        gi=D.c.I[i]/np.sqrt(p[i]); gj=D.c.I[j]/np.sqrt(p[j]); ctx=P['perm'][1:] if P['dest']==0 else P['perm'][2:]
        for X,b in zip(ctx,P['beta']):
            rf=2*D.proj(D.c.ctx[X],gi)-gi; chk('1-4|<g_j|P|g_i>|^2 = |(1-|g_j><g_j|)(2P-1)g_i|^2',1-4*abs(b)**2,sq(rf-gj*ip(gj,rf)))
        if P['dest']==0 and P['m'][0]>1:
            T=P['T'][0]; x=np.array([F[y,i]/np.sqrt(p[y]*p[i]) for y in T]); z=np.array([F[y,j]/np.sqrt(p[y]*p[j]) for y in T]); G=np.array([[np.vdot(x,x),np.vdot(x,z)],[np.vdot(z,x),np.vdot(z,z)]]); l1,l2=np.linalg.eigvalsh(G)
            ZY=np.sum(abs(x*z)**2)-abs(np.vdot(x,z))**2; S=sum(abs(x[a]*z[b]+x[b]*z[a])**2 for a in range(len(T)) for b in range(a))
            chk('det - 2(Z-Y) = sum|x_b z_c+x_c z_b|^2',l1*l2-2*ZY,S)
            for s in (1,-1):
                w=np.sum(abs(np.sqrt(p[i])*x+s*np.sqrt(p[j])*z)**2); ray=w/(p[i]+p[j])        # Rayleigh quotient of G at (sqrt p_i, s sqrt p_j)
                terms=[(9-1/(p[i]+p[j]))*w,ray-l1,l1*(1-l2),S]; chk('9|P_T(f_i+s f_j)|^2-2(Z-Y) = four terms',9*w-2*ZY,sum(terms))
                for t,nm in zip(terms,('(9-1/(p_i+p_j))w','Rayleigh-l1','l1(1-l2)','S')): pos('fastcancel term '+nm,t)
for k in dev: print('%-60s checked %6d largest deviation %.1e'%(k,n[k],dev[k]))
for k in low: print('smallest value of %-55s %.4f'%(k,low[k]))
