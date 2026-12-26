"""Diagnostic on triangle-free synthetic indefinite Hermitian examples.
Check all equalities, independently of any positivity assumption.
"""
from itertools import product
from random import Random

import numpy as np

from audit_disjoint_four import flow
from verify_opposite_triples import CASES, Side, Joint, Shared, forest, col, row

X = (0,1,2)
Y = (3,4,5)
Z = (6,7,8,9)


def support(code,low,other,reverse):
    g = np.zeros((10,10),bool)
    triples = ((0,3,5),(2,4,6),(1,3,7),(0,6,8),(2,5,9),(4,7,8),(1,6,9))
    for j,d in zip(low,forest(code)):
        g[j,list(d)] = True
    if len(low)==2:
        triples += ((2,3,8),)
    for j,d in zip(other+(Z[::-1] if reverse else Z),triples):
        g[j,list(d)] = True
    return g


def synthetic(x,y):
    rand = Random(954)
    c,b,a = (slice(i,i+10) for i in (0,10,20))
    t = np.array([rand.uniform(.3,1) for i in range(30)])
    for group in (c,b,a):
        t[group] *= 9/t[group].sum()
    g = np.diag(t.astype(complex))
    shared = (2,) if x=="12" else ()
    cb = support(x,X,Y,False)
    ca = support(y,Y+shared,X[:2] if shared else X,True)
    ba = ~(cb.T @ ca)
    for i,j,adj in ((c,b,cb),(c,a,ca),(b,a,ba)):
        g[i,j] = flow(adj,t[i],t[j],rand)
        g[j,i] = g[i,j].T.conj()
    return g,cb,ca


def assign_side(code,g,mask,low,other,b,a):
    s = Side(code,len(other))
    m = len(low)
    col = s.column
    vals = np.zeros(len(s.ids))
    vals[0] = 1
    seen = {0}

    def assign(q,x):
        if not q:
            assert abs(x)<1.e-7
            return
        assert len(q)==1
        j,b = next(iter(q.items()))
        if j in seen:
            assert abs(vals[j]*b-x)<1.e-7
        else:
            vals[j] = x/b
            seen.add(j)

    e = np.eye(30)
    def projector(base):
        return e[:,base:base+10] @ (g[base:base+10,:]/np.diag(g)[base:base+10,None])

    def labels(i):
        return [e[:,i],projector(a)[:,i],projector(b if i<10 else 0)[:,i]]

    def local(v,p):
        base = [e[:,:10].sum(axis=1)]
        for i in low+(v,)+tuple(b+j for j in s.U):
            base.extend(labels(i))
        visible = [base[k] for k in p]
        visible.append(e[:,[b+j for j in range(len(s.U),10) if mask[v,j]]].sum(axis=1))
        visible.extend(np.sum([labels(i) for i in other],axis=0))
        mat = np.column_stack(visible)
        return mat.T.conj() @ g @ mat

    def ray(m,i):
        j = row(i)
        return np.outer(m[:,j],m[j,:]).real/m[j,j].real

    used = []
    for z,((M,h),block) in enumerate(s.g.items()):
        vg = np.zeros((s.y+3,s.y+3))
        vh = np.zeros_like(vg)
        for v in (other if h else Z):
            def hit(p):
                return all(bool(M>>j&1)==mask[v,(p[col(j)]-col(0))//3] for j in s.U)
            mats = [local(v,p) for p in s.actions if hit(p)]
            if mats:
                used.append(v)
                vg += np.mean([w.real for w in mats],axis=0)/(10-m)
                vh += np.mean([ray(w,m) for w in mats],axis=0)/(10-m)
        for i,j in product(range(len(vg)),repeat=2):
            assign(block[i][j],vg[i,j])
        for i,j in product(s.fixed,repeat=2):
            assign(s.h[z](i,j),vh[i,j])
    assert sorted(used)==sorted(other+Z)
    for d in range(m):
        av = np.mean([ray(local(Z[0],p),d) for p in s.actions],axis=0)
        for key,j in s.ids.items():
            if key[0]=="d" and key[1][0]==row(d):
                _,u,v = key[1]
                vals[j] = av[u,v]
                seen.add(j)
    assert len(seen)==len(s.ids)
    return {k:vals[i] for k,i in s.ids.items()}


def check(x,y):
    global Y,Z
    Y = tuple(range(3,3+len(forest(y))-(x=="12")))
    Z = tuple(range(3+len(Y),10))
    g,cb,ca = synthetic(x,y)
    p = assign_side(x,g,cb,X,Y,10,20)
    if x=="12":
        q = assign_side(y,g,ca,Y+(2,),X[:2],20,10)
        s = Shared()
    else:
        q = assign_side(y,g,ca,Y,X,20,10)
        s = Joint(x,y)
    vals = np.zeros(len(s.ids))
    vals[0] = 1
    for k,i in s.ids.items():
        if i:
            j,v = (0,k) if x=="12" else k
            vals[i] = (p[v]+q[v])/2 if x==y else (p,q)[j][v]
    err = max(abs(sum(w*vals[i] for i,w in row.items())) for row in s.eq)
    print(x,y,len(s.eq),err,flush=True)
    assert err<1.e-7


if __name__=="__main__":
    for x,y in CASES+(("21","2"),("12","12")):
        check(x,y)
