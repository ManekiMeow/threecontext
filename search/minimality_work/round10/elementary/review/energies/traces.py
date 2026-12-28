"""curvature.py:69 and :71 against direct traces on formal configurations, and the word count behind them.
usage: traces.py spec [spec ...]   (specs as in compare.py)"""
import sys; from itertools import product
def words():
    """number of cyclic words P_a P_b ... of length n by reduced shape: 1, ab, abab, abc (zero), abac, ababc"""
    from collections import Counter; out={}
    for n in range(1,6):
        C=Counter()
        for w in product(range(3),repeat=n):
            r=[w[k] for k in range(n) if w[k]!=w[k-1]] or [w[0]]
            C[{1:'a',2:'ab'}.get(len(r)) or ('abc' if len(r)==3 else ('abab' if len(set(r))==2 else 'abac') if len(r)==4 else 'ababc' if max(r.count(x) for x in r)==2 else '?')]+=1
        out[n]=dict(C)
    return out
if __name__=='__main__':
    W=words(); print(W)
    # in terms of 30 = sum tr P, Q = sum_{A!=B} tr P_A P_B, K = sum_{A!=B} tr (P_A P_B)^2, C = sum_{(A,B,C)} tr P_A P_B P_C P_B, X = sum_A Re tr P_A (P_B P_C)^2
    # each shape is distributed evenly: 'ab' over 3 pairs (sum over pairs of tr = Q/2), 'abab' over 3 pairs (K/2), 'abac' over 3 letters (C/2), 'ababc' over 3 letters (X)
    from fractions import Fraction as Q
    tr={n:{'N':Q(w.get('a',0),3),'Q':Q(w.get('ab',0),6),'K':Q(w.get('abab',0),6),'C':Q(w.get('abac',0),6),'X':Q(w.get('ababc',0),3)} for n,w in W.items()}; print({n:{k:str(v) for k,v in t.items() if v} for n,t in tr.items()})
    co={5:16,4:-96,3:216,2:-216,1:81}; s={k:sum(co[n]*tr[n][k] for n in co) for k in 'NQKCX'}; const=30*s['N']-16*3*Q(3,2)**4; print('16 tr F(F-3/2)^4 off psi = %s + %s Q + %s K + %s C + %s X'%(const,s['Q'],s['K'],s['C'],s['X']))
    # K = D + Q/2 - 3/8
    res=(const-Q(3,8)*s['K'],s['Q']+s['K']/2,s['K'],s['C'],s['X']); print('with K = D+Q/2-3/8: const, Q, D, C, X =',*res); assert res==(-207,8,-16,-32,160)
    from compare import *
    r71=M.rows('I','curvature.py:apply:71')[0]; r69=M.rows('E','curvature.py:apply:69')[0]
    for a in sys.argv[1:]:
        cfg=spec(a); x=M.x(cfg); p=cfg.p; u=np.sqrt(p); G=cfg.F/np.outer(u,u); I=np.eye(30); c=[slice(0,10),slice(10,20),slice(20,30)]; E=G-1.5*I; tr_=lambda m:np.real(np.trace(m))
        T=16*(tr_(G@E@E@E@E)-3*1.5**4); H=4*G@G@G-12*G@G+9*G-9*np.outer(u,u); Y=sum((abs(H[k,k])**2).sum() for k in c)
        B=lambda i,j:G[c[i],c[j]]; q=sum(tr_(B(i,j)@B(j,i)) for i in range(3) for j in range(3) if i!=j); K=sum(tr_(B(i,j)@B(j,i)@B(i,j)@B(j,i)) for i in range(3) for j in range(3) if i!=j)
        Cc=sum(tr_(B(i,j)@B(j,k)@B(k,j)@B(j,i)) for i in range(3) for j in range(3) for k in range(3) if len({i,j,k})==3); X5=sum(tr_(B(i,j)@B(j,k)@B(k,j)@B(j,k)@B(k,i)) for i,j,k in ((0,1,2),(1,2,0),(2,0,1)))
        poly=160*X5-16*(K-q/2+.375)-32*Cc+8*q-207
        # K_d - sum: sum over ordered (A,B) of Re tr P_A P_B P_A 4E^2 = Q + 16 X - 54
        S=sum(tr_(B(i,j)@B(j,i)@H[c[i],c[i]]) for i in range(3) for j in range(3) if i!=j)
        print(a,'16 tr F E^4: %.10f  polynomial %.10f | sum_X |P_X 4E^2 P_X|^2 = %.10f | row 71: %.10f  direct %.10f | sum tr(P_A P_B P_A 4E^2)-(Q+16X-54) = %.1e, row 69: %.1e | Q %.4f D %.4f C %.4f X %.4f'%(T,poly,Y,M.value(r71,x),10*(T-Y),S-(q+16*X5-54),M.value(r69,x),q,K-q/2+.375,Cc,X5),flush=True)
