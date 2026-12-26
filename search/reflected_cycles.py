"""Four-cycle extension of reflected_profiles, using integer certificates.

NumPy and SciPy suggest coefficients and multipliers. No graphs are generated.
"""
from collections import Counter
from itertools import combinations_with_replacement

import numpy as np
from reflected_profiles import K, W, System


def profiles_for(D, R):
    # Groups are (degree deficit, common neighbours with root, size).
    for x in (0, 1):
        d = 3-x
        for h in range(max(0, d-(10-D)), min(d, D)+1):
            for r in range(min(R or 3, (2*d-h)//2)+1):
                k = 2*d-h-2*r
                for a2 in range(min(D-x, r)+1 if not x else 1):
                    for a1 in range(min(D-x-a2, k)+1):
                        a0 = D-x-a2-a1
                        if a0 > 9-k-r:
                            continue
                        groups = [(x,-1,1), (0,0,9-k-r-a0), (1,0,a0),
                                  (0,1,k-a1), (1,1,a1), (0,2,r-a2), (1,2,a2)]
                        yield (x,h,r,a2,a1), [g for g in groups if g[2]]


def columns(groups):
    for y in (0, 1):
        for indices in combinations_with_replacement(range(len(groups)),3-y):
            c = tuple(indices.count(i) for i in range(len(groups)))
            if any(j>m or (j and ((c[0] and g==0) or (not c[0] and g==3-x)))
                   for j,(x,g,m) in zip(c,groups)):
                continue
            s = sum(x*j for j,(x,_,_) in zip(c,groups))
            yield y,s,c


def problem(D, R, Rmin):
    lp = System()
    E, L = lp.eq, lp.le
    profiles = {}
    counts = (10-D, D)
    lp.rhs["mark"] = 1
    for x,m in enumerate(counts):
        lp.rhs["degree",x] = m
    for t,groups in profiles_for(D, R):
        x,h,rep,*_=t
        a=(x,h)
        d=3-x
        for mark in (0,1):
            k=(t,mark)
            n=lp.var(-(54+8*d+4*h-D)*(1-mark))
            E["mark"][n]=mark
            E["degree",x][n]=1
            L["cap",t][n]=x-15*mark
            E["opposite",a][n]=-10
            E["marked opposite",a][n]=-1
            if R is None:
                L["repeat",k][n]=2*Rmin-2*rep
            else:
                E["repeat",k][n]=2*rep-2*R
            E["marked repeat"][n]=2*rep*mark-rep
            for y,m in enumerate(counts):
                E["column degree",k,y][n]=-m
            E["small",k][n]=-h
            for i,(xi,gi,mi) in enumerate(groups):
                E["incidence",k,i][n]=-mi*(3-xi)
                if gi>0:
                    E["share",k,i][n]=-mi*gi
            cols={}
            for y,s,c in columns(groups):
                j=lp.var()
                b=(y,s)
                cols[j]=(b,c)
                E["column degree",k,y][j]=1
                E["small",k][j]=y*c[0]
                for i,(xi,gi,mi) in enumerate(groups):
                    if c[i]:
                        E["incidence",k,i][j]=c[i]
                        if gi>0:
                            E["share",k,i][j]=c[i]*c[0]
                # The column labels reappear as roots with orientations reversed.
                E["opposite",b][j]=1
                E["marked opposite",b][j]=mark
                if a!=b:
                    E["swap",min(a,b),max(a,b),c[0]][j]=1 if a<b else -1
            # Ordered pairs of non-root vertices by group and intersection.
            twice={}
            for i,(xi,gi,mi) in enumerate(groups[1:],1):
                E["pair",x,xi,gi][n]+=mi
                E["pair",xi,x,gi][n]-=mi
                E["marked pair",x,xi,gi][n]+=(mark-1)*mi
                E["marked pair",xi,x,gi][n]+=mark*mi
                for l,(xl,gl,ml) in enumerate(groups[1:],1):
                    total=mi*(ml-(i==l))
                    if not total:
                        continue
                    if i<=l and min(xi,xl)==0:
                        # When i=l count both orders.
                        j=lp.var()
                        twice[i,l]=twice[l,i]=j
                        factor=1 if i==l else 2
                        if R is None:
                            L["repeat",k][j]=-factor
                        else:
                            E["repeat",k][j]=factor
                        E["marked repeat"][j]=factor*mark
                    meet=Counter({j:c[i]*(c[l]-(i==l)) for j,(_,c) in cols.items()
                                  if c[i]*(c[l]-(i==l))})
                    for s in range(3):
                        # s=2: repeats. s=1: multiplicity minus twice repeats.
                        # s=0: total minus multiplicity plus repeats.
                        c=Counter()
                        if s==0:
                            c[n]=total
                            c.subtract(meet)
                        if s==1:
                            c.update(meet)
                        if (i,l) in twice:
                            c[twice[i,l]]=(1,-2,1)[s]
                        if not c:
                            continue
                        if i<=l and s<2:
                            L["positive",k,i,l,s].subtract(c)
                        if gi+gl>d+s:
                            E["impossible",x,xi,xl,gi,gl,s].update(c)
                        if mark:
                            E["marked pair",xi,xl,s].update(c)
                        z=("triple",x,xi,xl,gi,gl,s)
                        rev=("triple",xi,x,xl,gi,s,gl)
                        if z!=rev:
                            E[z].update(c)
                            E[rev].subtract(c)
            if not mark:
                profiles[t]=a,n,lp.var(20),groups,cols
    return lp,profiles


def fill(row,data,alpha,z,tau,base,skew):
    """Exact lower bound using alpha,z,tau in units of 1/K.
    base[(b,e)] is the integer-valued unidirectional coefficient b0+b1*e.
    skew[(a,b,e)]=-skew[(b,a,e)].
    """
    a,n,v,groups,cols=data
    d=3-a[0]
    aa,tt,*zz=[round(K*float(x)) for x in (alpha,tau,*z)]
    norm=sum(mi*(zi-aa*(i==0))**2 for i,(zi,(_,_,mi)) in enumerate(zip(zz,groups)))
    row[n]=4*K*(aa*(10+d)+10*(base[a,1]-base[a,0]))-20*norm
    row[v]=-W
    for j,(b,c) in cols.items():
        p=base[b,0]+c[0]*base[b,1]+skew[a,b,c[0]]
        w=tt+p+sum(i*l for i,l in zip(zz,c))
        row[j]=4*K*p-10*w*w


def initialize(lp,pr):
    labels=sorted(set(a for a,n,v,groups,cols in pr.values()))
    global_keys=[("base",a,e) for a in labels[:-1] for e in range(2)]
    cells={(min(a,b),max(a,b),c[0]) for a,n,v,groups,cols in pr.values()
           for b,c in cols.values() if a!=b}
    global_keys += [("skew",*key) for key in sorted(cells)]
    index={k:i for i,k in enumerate(global_keys)}
    length=len(index)
    data={}
    for k,item in pr.items():
        a,n,v,groups,cols=item
        mass=np.array([m for _,_,m in groups])
        z=[(5 if g==-1 else int(g==0))/3+1/30 for _,g,_ in groups]
        tau=-sum(q*(3-x)*m for q,(x,g,m) in zip(z,groups))/10
        fill(lp.le["test",0,k],item,3,z,tau,Counter(),Counter())
        C=np.array([c for b,c in cols.values()],float)
        P=np.zeros((len(cols),length))
        for i,(b,c) in enumerate(cols.values()):
            for e in range(2):
                j=index.get(("base",b,e))
                if j is not None:
                    P[i,j]=c[0] if e else 1
            if a!=b:
                j=index[("skew",min(a,b),max(a,b),c[0])]
                P[i,j]=1 if a<b else -1
        linear=np.zeros(length)
        for e in range(2):
            j=index.get(("base",a,e))
            if j is not None:
                linear[j]=1 if e else -1
        # Variables (alpha,tau,z), then global coefficients.
        local=np.column_stack((np.zeros(len(C)),np.ones(len(C)),C))
        Q=np.diag(np.r_[1.,0.,mass])
        Q[0,2]=Q[2,0]=-1
        b=np.r_[1+(3-a[0])/10,np.zeros(len(mass)+1)]
        data[k]=(list(cols),local,P,Q,b,linear)
    return index,data


def generate(lp,pr,aux,sol,it):
    index,data=aux
    H=np.zeros((len(index),)*2)
    ell=np.zeros(len(index))
    response={}
    for k,(a,n,v,groups,cols) in pr.items():
        idx,T,P,Q,b,linear=data[k]
        if sol[n]<1e-8:
            continue
        w=sol[idx]/sol[n]
        A=Q+.5*T.T@(T*w[:,None])
        B=.5*T.T@(P*w[:,None])
        M=np.linalg.solve(A,np.column_stack((b,-B)))
        H+=sol[n]*(.5*P.T@(P*w[:,None])+B.T@M[:,1:])
        ell+=sol[n]*(linear+P.T@w/10-B.T@M[:,0])
        response[k]=M
        alpha,tau,*z=M[:,0]
        fill(lp.le["test",it,k],pr[k],alpha,z,tau,Counter(),Counter())
    y=np.linalg.lstsq(H,ell,rcond=1e-8)[0]
    base,skew=Counter(),Counter()
    for key,j in index.items():
        m=round(K*float(y[j]))
        if key[0]=="base":
            _,a,e=key
            base[a,e]=m
        else:
            _,a,b,e=key
            skew[a,b,e]=m
            skew[b,a,e]=-m
    row=lp.le["test",it,"all"]
    for k,item in pr.items():
        if k in response:
            alpha,tau,*z=response[k]@np.r_[1,y]
        else:
            z=[(5 if g==-1 else int(g==0))/3+1/30 for _,g,_ in item[3]]
            tau=-sum(q*(3-x)*m for q,(x,g,m) in zip(z,item[3]))/10
            alpha=3
        fill(row,item,alpha,z,tau,base,skew)



def check(D, R=None, Rmin=1):
    lp, pr = problem(D, R, Rmin)
    aux = initialize(lp, pr)
    for it in range(75):
        res = lp.solve()
        value, den = lp.check(res, mass_bound=900)
        if value > 0:
            print(f"D={D} R={R} Rmin={Rmin} rounds={it+1} bound {value/den:.7f}", flush=True)
            return
        generate(lp, pr, aux, res.x, it+1)
    raise ArithmeticError(f"no certificate for D={D}, R={R}, Rmin={Rmin}")


if __name__ == "__main__":
    check(1, R=1)
    check(1, Rmin=2)
    for D in range(2, 10):
        check(D)
