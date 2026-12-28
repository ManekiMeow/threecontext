"""pair_charge.py: my own statement of the three lines, evaluated with S=2F-3-3J applied to vectors.
:50   100 E_d[ sum_{j in N} ( delta_j <x|1-J|y> - Re conj(<S g_j|x>)<S g_j|y> ) ],  x,y in (rho,u,v), N = neighbours of i in Y or its complement in Y
:18   100 [ |a><a| ] for the pair (S g_i, S g_j):  Gram matrix of ... = [[10 t_i-9 t_i t_j, .],[., 10 t_j - 9 t_i t_j]]
:26   100[(1-9p_i)(1-9p_j) - |<S g_j|S g_i>|^2]"""
from own import *
def run(n,M,R,seed=0,mut=None,spread=.02,cfg=None):
    cfg=cfg or cfg_of(COV[n],seed,spread); x=M.x(cfg); o=O(cfg); dl=1-9*o.p*(1 if mut!='delta' else 10/9); S=o.S if mut!='S' else 2*o.Fop-3*np.eye(30)-2*o.J
    Sg=[S@y for y in o.g]; roots=list(o.roots()); B=defaultdict(lambda:np.zeros((3,3))); E=defaultdict(lambda:np.zeros(4)); pro=np.eye(30)-o.J
    for r in roots:
        vec=[r.rho,r.u,r.v]; G=np.array([[np.real(o.ip(a,pro@b)) for b in vec] for a in vec])
        for j in range(10*r.Y,10*r.Y+10):
            c=np.array([o.ip(Sg[j],a) for a in vec]); B[r.d,bool(o.a[r.i,j])]+=100/60*(dl[j]*G-np.real(np.outer(c.conj(),c)))
            if o.a[r.i,j]:
                h=o.d(j,r.X,r.Z); hh=o.ip(Sg[j],Sg[r.i]); w=1/600
                E[r.d,h]+=w*np.array([10*r.t-9*r.t*o.t[j],10*np.real(hh)*np.sqrt(r.t*o.t[j]),10*o.t[j]-9*r.t*o.t[j],100*(1-9*o.p[r.i])*(1-9*o.p[j])-100*abs(hh)**2])
    for row in M.rows('G','pair_charge.py:grouped:50'):
        d,k=tuple(row.loc['d']),row.loc['edge']; R.add(':50 '+('adjacent' if k else 'not adjacent'),B[d,k],M.value(row,x),1,(n,d,k))
    for row in M.rows('G','pair_charge.py:add:18'):
        pass
    for row in M.rows('I','pair_charge.py:profile:26'):
        k=(tuple(row.loc['d']),tuple(row.loc['h'])); R.add(':26',E[k][3],M.value(row,x),1,(n,k))
    I=[r for r in M.rows('I','pair_charge.py:profile:26')]; G=M.rows('G','pair_charge.py:add:18')
    for a,b in zip(I,G):
        k=(tuple(a.loc['d']),tuple(a.loc['h'])); e=E[k]; R.add(':18',np.array([[e[0],e[1]],[e[1],e[2]]]),M.value(b,x),1,(n,k))
    return classes_of(COV[n])
if __name__=='__main__':
    M=Model(); R=Report(); C=Counter()
    for n in [3,0,1,10,27,39]: C.update(set(run(n,M,R,n)))
    print('classes met',len(C)); R.show()
    for mut in ('delta','S'):
        Q=Report(); run(3,M,Q,0,mut); print('mutation',mut); Q.show()
