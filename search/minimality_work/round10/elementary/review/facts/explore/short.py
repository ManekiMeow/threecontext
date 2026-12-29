"""Exploration: the reduced convex problem for the six-cycle with a fourth row that sees column 3 (nothing assumed about columns 4, 5).
Per column j:  t_j >= sum_i o_ij^2/t_i + (t_j-sum o)^2/(9-e) + 4 c_j^2/t_{j-3} + 4 (t_j-c_j)^2/rho_j ,  rho_3 = 6 (six other rows), rho_4 = rho_5 = 9-e."""
import cvxpy as cp, numpy as np
kap=lambda m,a:min((m-(1+a)*k)**2/(m*k) for k in range(1,m+1))
def solve(a,contact=(3,),noncontact=()):
    t=cp.Variable(6); o={(i,j):cp.Variable() for i in range(3) for j in (3,4,5) if j!=i+3}; c={j:cp.Variable() for j in (3,4,5)}; e=t[0]+t[1]+t[2]; v=t[3]+t[4]+t[5]; q=cp.quad_over_lin
    con=[t[i]==sum(o[i,j] for j in (3,4,5) if j!=i+3) for i in range(3)]+[t>=0,t<=1]
    for j in (3,4,5):
        I=[i for i in range(3) if i!=j-3]; so=sum(o[i,j] for i in I)
        con.append(t[j]>=sum(q(o[i,j],t[i]) for i in I)+(cp.square(t[j]-so)/6 if j in noncontact else q(t[j]-so,9-e))+4*q(c[j],t[j-3])+(4*cp.square(t[j]-c[j])/6 if j in contact else 4*q(t[j]-c[j],9-e)))
    th=36*a-9*a*a-18+9*kap(7,a); p=cp.Problem(cp.Maximize((6*a-3)*e+(5-2*a+kap(7,a))*v-4*sum(c.values())),con); p.solve(solver=cp.CLARABEL); return p.value-th,[round(float(x),4) for x in t.value],{k:round(float(x.value),4) for k,x in c.items()},{k:round(float(x.value),4) for k,x in o.items()}
if __name__=='__main__':
    for a in (1.5,1.55,1.6,1.65,5/3,1.7,1.75):
        print('a=%.4f'%a,'no fourth row %.4f'%solve(a,())[0],'| contact 3: %.4f'%solve(a)[0],'| contact 3, none at 4,5: %.4f'%solve(a,(3,),(4,5))[0],'| contacts 3,4: %.4f'%solve(a,(3,4))[0])
    print(solve(1.65)); print(solve(5/3))
