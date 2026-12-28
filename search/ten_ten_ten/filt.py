"""Pair types left after further graph facts. usage: filt.py MODEL.pkl OUT.txt fact[,fact]   facts: two (3.93l, sizes 2/8), mid (3.93k, sizes 4-6), three (3.93n, sizes 3/7)"""
import pickle,sys; from collections import Counter
def types(path):
    d=pickle.load(open(path,'rb')); out={}
    for k,v in d['pairs'].items(): out.setdefault(v[0],(k,v[1],v[2]))
    return out
def ok(k,d,e,strict,sizes=None):
    """strict: set of sizes s for which every s events of one context have more than s neighbours in any other"""
    c,edge,n=k; hall=lambda m,u:m==0 or (m<=u-(m in strict))   # m events whose neighbours lie in u places
    for x in (d,e):
        if not hall(x[0],10-x[1]) or not hall(x[1],10-x[0]): return False
    if c[1]==0:
        for b,z in ((n[1],n[2]),(n[2],n[1])):
            if not hall(2,sum(b)) or not hall(z[2],10-sum(b)) or not hall(sum(b),10-z[2]): return False
    elif not edge:
        m=n[2][2]
        for u in (d[0],e[0]):
            if not hall(m,10-u) or not hall(u,10-m): return False
    else:
        if d[1]+e[1]>10: return False      # only disjointness of the two neighbourhoods; no strictness here
    return True
if __name__=='__main__':
    T=types(sys.argv[1]); st=set()
    for f in sys.argv[3].split(','): st|={'two':{2,8},'mid':{4,5,6},'three':{3,7},'none':set()}[f]
    L=[t for t,(k,d,e) in T.items() if ok(k,d,e,st)]; open(sys.argv[2],'w').write(' '.join(map(str,sorted(L)))); n=lambda a:min(a,a[::-1]); C=Counter()
    for t in L: k,d,e=T[t]; [C.update([x]) for x in {n(d),n(e)}]
    print(sys.argv[3],'types left',len(L),'of',len(T),dict(sorted(C.items())))
