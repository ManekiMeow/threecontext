"""The classes of line build:195: reduced words of length at most six that begin and end with b or c, up to rotation, reversal and renaming of the letters of the cyclic word a W"""
from itertools import product,permutations
def red(w):
    o=''
    for x in w:
        if not o or o[-1]!=x: o+=x
    return o.strip('a')
def cyc(w):
    """canonical form of the trace of A W"""
    t='a'+w if w else 'a'
    while len(t)>1 and t[0]==t[-1]: t=t[:-1]
    best=None
    for q in permutations('abc'):
        m=dict(zip('abc',q)); u=''.join(m[x] for x in t)
        for r in (u,u[::-1]):
            for i in range(len(r)):
                c=r[i:]+r[:i]
                if best is None or c<best: best=c
    return best
W=sorted({red(w) for n in range(7) for w in product('abc',repeat=n)},key=lambda w:(len(w),w)); C={}
for w in W: C.setdefault(cyc(w),[]).append(w)
half=lambda w:min(w,w[::-1])
for c,v in sorted(C.items(),key=lambda z:(len(z[0]),z[0])): print(c,'words up to reversal',sorted({half(w) for w in v},key=lambda w:(len(w),w)))
print('classes',len(C),'words up to reversal',len({half(w) for w in W}))
