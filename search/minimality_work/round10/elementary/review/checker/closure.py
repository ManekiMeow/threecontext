"""Own zero propagation on the stored rows (numpy work lists, written from scratch).
A variable is dead if it is 0 for every realization of the case.  Rules, applied until nothing changes:
 (Z1) equation: exactly one live term -> that variable is dead
 (Z2) equation whose live terms are all known to be nonnegative variables with coefficients of one sign -> all dead
 (Z3) inequality (>=0) whose live terms are all nonnegative variables with negative coefficients -> all dead
 (Z4) Gram block: a diagonal entry without live terms -> all entries of that row are 0 and count as equations; Z3 applies to diagonal entries
Records for every dead variable the reason (rule,row) in order, so that a proof can be printed."""
import numpy as np,collections
class Closure:
    def __init__(s,m,lines,allowed,positive):
        """allowed: predicate(kind,line name) for rows that may be used; positive: set of variables known to be >= 0"""
        s.m=m; s.pos=set(positive); s.dead={}; s.order=[]
        name=lambda kind:np.array([allowed(kind,l) for l in lines[kind]]+[False])[m[kind+'_line']]
        s.use={k:name(k) for k in 'EIG'}; F,P=m['G_first'],m['G_p']
        # rows as uniform list: (type, start, end, extra); type 0 equation, 1 inequality or diagonal entry, 2 off-diagonal entry with its two diagonal entries
        s.rows=[]; s.J=[]; s.V=[]; add=s.rows.append
        for k in np.flatnonzero(s.use['E']).tolist(): add((0,'E',int(m['E_p'][k]),int(m['E_p'][k+1]),(k,)))
        for k in np.flatnonzero(s.use['I']).tolist(): add((1,'I',int(m['I_p'][k]),int(m['I_p'][k+1]),(k,)))
        s.off=collections.defaultdict(list)
        for k in np.flatnonzero(s.use['G']).tolist():
            n=int(m['G_size'][k]); e=int(F[k]); base=len(s.rows); diag=[]
            for a in range(n): q=e+a*(a+1)//2+a; diag.append(len(s.rows)); add((1,'G',int(P[q]),int(P[q+1]),(k,a,a)))
            for a in range(n):
                for b in range(a):
                    q=e+a*(a+1)//2+b
                    if P[q]!=P[q+1]: s.off[diag[a]].append(len(s.rows)); s.off[diag[b]].append(len(s.rows)); add((2,'G',int(P[q]),int(P[q+1]),(k,a,b,diag[a],diag[b])))
        s.at=collections.defaultdict(list)
        for i,(t,k,p,q,x) in enumerate(s.rows):
            for j in m[k+'_j'][p:q].tolist(): s.at[j].append(i)
        for i,(t,k,p,q,x) in enumerate(s.rows):       # rows c*x>=0 with one variable and c>0
            if t==1 and q-p==1 and m[k+'_v'][p]>0: s.pos.add(int(m[k+'_j'][p]))
    def live(s,i): t,k,p,q,x=s.rows[i]; return [(j,v) for j,v in zip(s.m[k+'_j'][p:q].tolist(),s.m[k+'_v'][p:q].tolist()) if j not in s.dead]
    def kill(s,j,why): assert j!=0,('contradiction',why); s.dead[j]=why; s.order.append(j)
    def run(s,start=()):
        for j,why in start:
            if j not in s.dead: s.kill(j,why)
        queue=collections.deque(range(len(s.rows))); inq=np.ones(len(s.rows),bool)
        def wake(L):
            for i in L:
                if not inq[i]: inq[i]=True; queue.append(i)
        while queue:
            i=queue.popleft(); inq[i]=False; t,k,p,q,x=s.rows[i]; L=s.live(i)
            if not L:
                if t==1 and k=='G': wake(s.off[i])
                continue
            if t==2 and s.live(x[3]) and s.live(x[4]): continue
            neg=all(v<0 and j in s.pos for j,v in L); eq=t!=1
            if neg or eq and (len(L)==1 or all(v>0 and j in s.pos for j,v in L)):
                for j,v in L: s.kill(j,(k,)+x[:3]); wake(s.at[j])
        return s
