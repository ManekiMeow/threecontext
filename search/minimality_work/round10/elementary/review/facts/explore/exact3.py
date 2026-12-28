from fractions import Fraction as Q
def table(al,be,de,x,y,z,g,a=Q(5,3),show=True):
    kap=min((7-(1+a)*k)**2/(7*k) for k in range(1,8)); m=(x*z-1)/be; assert m*de==y*z,(m*de,y*z)
    K=(9*a*a-36*a+18-9*kap,6*a-3,5-2*a+kap,Q(0),Q(-4))
    S1=(27*al*al,3*be*be-2*be+6*al*be,1-6*al,3*de*de+2*al*de,-4*be); S2=(Q(9),x*x-2*x-2*x*z,z*z-2*z,y*y-2*y,4*x*z); O=(Q(-3),Q(1),Q(0),Q(1),Q(0))
    T=[k+g*o+m*s+r for k,o,s,r in zip(K,O,S1,S2)]; val={(e,v):T[0]+T[1]*e+T[2]*v+max(T[3],0) for e,v in ((2,2),(2,3),(3,3))}
    if show: print('m',m,'kappa',kap,'K',list(map(str,K)),'total const,e,v,t6,c:',list(map(str,T)),[round(float(t),6) for t in T],{k:round(float(w),5) for k,w in val.items()})
    return max(val.values()),T
if __name__=='__main__':
    q=Q
    print(table(q(6,31),q(3,10),q(1,16),q(2),q(10,33),q(11,6),q(39,200))[0])
    print(table(q(7,36),q(3,10),q(1,16),q(2),q(10,33),q(11,6),q(39,200))[0])
    # other nice combinations: search over delta=1/16 or 1/15.., alpha, beta, z, x=2, y = m de/z
    best=[]
    for al in {q(i,j) for j in range(1,37) for i in range(1,j) if .185<i/j<.202}:
        for be in {q(i,j) for j in range(1,17) for i in range(1,j) if .27<i/j<.34}:
            for z in {q(i,j) for j in range(1,13) for i in range(1,3*j) if 1.75<i/j<1.95}:
                for x in (q(2),q(19,10),q(39,20),q(15,8)):
                    m=(x*z-1)/be
                    for de in (q(1,14),q(1,15),q(1,16),q(1,17),q(1,18),q(1,20)):
                        y=m*de/z
                        ct=m*(3*de*de+2*al*de)+y*y-2*y
                        for g in (q(1,5),q(3,16),q(4,21),q(5,26),q(7,36),q(39,200),q(19,100),q(9,50)):
                            if g<=-ct:
                                w,T=table(al,be,de,x,y,z,g,show=False)
                                if w<-q(1,300): best.append((sum(t.denominator for t in (al,be,de,x,y,z,g,m))+T[0].denominator//1000,float(w),*map(str,(al,be,de,x,y,z,g,m))))
    best.sort(); print(len(best)); [print(b) for b in best[:15]]
