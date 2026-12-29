"""curvature.py:49.  Search a real symmetric positive semidefinite 7x7 matrix M on the vectors psi, f_i, f_j, u_i=P_B f_i, v_i=P_C f_i, u_j=P_B f_j, v_j=P_C f_j with
 sum M_kl Re<x_k|x_l> = c0 - 90(p_i+p_j) + 540 Re<u_i|v_j>   for all vectors with  <psi|f>=<psi|u>=<psi|v>=p, |f|^2=p, <f|u>=|u|^2, <f|v>=|v|^2, <u_i|v_i>=<u_j|v_j>=<f_i|f_j>=0,
 <f_i|u_j>=<u_i|f_j>=<u_i|u_j>, same for v. Minimise c0."""
import cvxpy as cp, numpy as np
n=['psi','fi','fj','ui','vi','uj','vj']; k={a:i for i,a in enumerate(n)}
M=cp.Variable((7,7),PSD=True); m=lambda a,b:M[k[a],k[b]]; c0=cp.Variable()
con=[m('psi','psi')==c0]
for i in 'ij':
    j='j' if i=='i' else 'i'
    con+=[m('f'+i,'f'+i)+2*m('psi','f'+i)+2*m('psi','u'+i)+2*m('psi','v'+i)==-90, m('u'+i,'u'+i)+2*m('f'+i,'u'+i)==0, m('v'+i,'v'+i)+2*m('f'+i,'v'+i)==0]
con+=[2*m('ui','uj')+2*m('fi','uj')+2*m('fj','ui')==0, 2*m('vi','vj')+2*m('fi','vj')+2*m('fj','vi')==0, 2*m('ui','vj')==540, m('vi','uj')==0]
p=cp.Problem(cp.Minimize(c0),con); p.solve(solver=cp.CLARABEL); print(p.status,c0.value); np.set_printoptions(precision=4,suppress=True,linewidth=200); print(n); print(M.value); w,V=np.linalg.eigh(M.value); print('eig',w)
