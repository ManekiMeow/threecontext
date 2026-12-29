"""Diagnostic only. Check the identities on indefinite Hermitian examples."""
from itertools import product
from random import Random

import numpy as np

from verify_disjoint_four import Pivot, SUPPORT, group, move, f


def flow(pattern,rows,cols,rand):
    """Fill a connected bipartite graph with prescribed real margins."""
    ans = np.zeros((10,10),complex)
    left,right = [*range(10)],[*range(10,20)]
    queue = [0]
    parent = {}
    for i in queue:
        for j in (left if i>=10 else right):
            a,b = min(i,j),max(i,j)-10
            if pattern[a,b] and j not in queue:
                queue.append(j)
                parent[j] = i
    if len(queue)<20:
        raise ValueError("disconnected")
    for a,b in product(range(10),repeat=2):
        if pattern[a,b] and parent.get(a)!=b+10 and parent.get(b+10)!=a:
            ans[a,b] = complex(rand.uniform(-1,1),rand.uniform(-1,1))
    for j in queue[:0:-1]:
        a,b = min(j,parent[j]),max(j,parent[j])-10
        ans[a,b] = rows[a]-ans[a,:].sum() if j<10 else cols[b]-ans[:,b].sum()
    assert np.allclose(ans.sum(axis=0),cols)
    assert np.allclose(ans.sum(axis=1),rows)
    return ans


def synthetic(masks,rand):
    """Gram on psi, f, P, T with arbitrary centered Hermitian P-products."""
    support = np.array([[bool(mask>>j & 1) for j in range(10)] for mask in masks])
    t = np.array([rand.uniform(.75,.95) for i in range(20)])
    for a in (0,10):
        t[a:a+10] *= 9/t[a:a+10].sum()
    g = np.diag(t.astype(complex))
    k = g.copy()
    g[:10,10:] = flow(support,t[:10],t[10:],rand)
    g[10:,:10] = g[:10,10:].T.conj()
    k[:10,10:] = flow(~support,t[:10],t[10:],rand)
    k[10:,:10] = k[:10,10:].T.conj()
    centering = np.eye(10)-np.ones((10,10))/10
    for a in (0,10):
        h = np.array([[complex(rand.random(),rand.random()) for j in range(10)] for i in range(10)])
        k[a:a+10,a:a+10] += centering@(h+h.T.conj())@centering
    proj = (g-np.diag(t))/t[:,None]
    basis = np.eye(40)
    v = np.column_stack([basis[:,:10].sum(axis=1)]+
                        [z for i in range(20) for z in (basis[:,i],basis[:,20+i],basis[:,:20]@proj[:,i])])
    full = v.T.conj()@np.block([[g,k],[k,k]])@v
    return full


def check(pivot,omitted,simple=False):
    s = Pivot(pivot,omitted,simple)
    acts = list(group(pivot))
    rand = Random(pivot)
    choices = sorted({move(mask,q) for mask in s.g for q,_,_ in acts})
    for trial in range(30):
        extra = rand.sample(choices,5)
        try:
            gram = synthetic(SUPPORT+(pivot,)+tuple(extra),rand)
            break
        except ValueError:
            pass
    else:
        raise ValueError("no connected diagnostic example")

    vals = np.zeros(len(s.ids))
    vals[0] = 1
    seen = {0}

    def assign(q,x):
        if not q:
            assert abs(x)<1.e-7
            return
        assert len(q)==1
        j,a = next(iter(q.items()))
        if j in seen:
            assert abs(vals[j]*a-x)<1.e-7
        else:
            vals[j] = x/a
            seen.add(j)

    def form(v,p):
        ix = [0]+[f(i)+k for i in [*range(5),v,*range(10,20)] for k in range(3)]
        ix = [ix[u] for u in p]
        return gram[np.ix_(ix,ix)]

    def ray(g,i):
        a = f(i)
        return (np.outer(g[:,a],g[a,:])/g[a,a]).real

    for j,(mask,G) in enumerate(s.g.items()):
        g = np.zeros((49,49))
        h = g.copy()
        for v,actual in enumerate(extra,5):
            mats = [form(v,p) for q,_,p in acts if move(mask,q)==actual]
            if mats:
                g += np.mean([u.real for u in mats],axis=0)/5
                h += np.mean([ray(u,5) for u in mats],axis=0)/5
        for a,b in product(range(49),repeat=2):
            assign(G[a][b],g[a,b])
        if not simple:
            for a,b in product(s.labels,repeat=2):
                assign(s.h[j](a,b),h[a,b])
    for i in range(5):
        h = np.mean([ray(form(5,p),i) for _,_,p in acts],axis=0)
        for key,j in s.ids.items():
            if key[0]=="d" and key[1][0]==f(i):
                _,a,b = key[1]
                vals[j] = h[a,b]
                seen.add(j)
    assert len(seen)==len(s.ids)
    err = max(abs(sum(x*vals[j] for j,x in q.items())) for q in s.eq)
    print(pivot,len(s.eq),err,flush=True)
    assert err<1.e-7


if __name__=="__main__":
    from verify_disjoint_four import cases
    for pivot,omitted in cases():
        check(pivot,omitted)
