"""Which of the zero rules and bounds does my leftover bound need?  And: does myverify.py refuse malformed certificates?"""
import copy,wsum as W, mytypes as T, apriori as A, myverify as V
from fractions import Fraction as F
m,lines=W.load(); ids=T.load(); occ,van,bnd=T.occurs,A.vanishes,A.bound; short=lambda c,x:'%.6g'%float(x/-c)
def rule(skip):
    """occurs() without one hand rule; the rule is recognized by comparing with the list without hand rules"""
    def f(k,case,extra=True):
        if occ(k,case,True): return True
        if not occ(k,case,False): return False
        d,e=T.degrees(k); c,edge,n=k
        if case=='noleaf': r='S'
        elif any(sorted(x)==[1,2] for x in (d,e)): r='R1'
        elif edge: r='R2'
        elif d[1]==e[1]==1 and 9 in (d[0],e[0]): r='R3'
        else: r='R4'
        return r==skip
    return f
for case in ('noleaf','leaf'):
    cert=W.certificate(case); res=W.wsum(m,cert); c=res.pop(0); out={'all rules':V.bound(res,ids,case)[0]}
    for r in (('S',) if case=='noleaf' else ('R1','R2','R3','R4')): T.occurs=rule(r); out['without '+r]=V.bound(res,ids,case)[0]
    T.occurs=occ; A.vanishes=lambda q:False; out['without the zeros from "no triangle"']=V.bound(res,ids,case)[0]; A.vanishes=van
    w=A.whole; A.whole=lambda *a:False; out['without <S,f>=p for a whole neighbourhood']=V.bound(res,ids,case)[0]; A.whole=w
    print(case,'leftover/|constant|:',{k:short(c,x) for k,x in out.items()},flush=True)
cert=W.certificate('noleaf'); ok={k:[l not in V.REFUSED and V.assigned(k,l) and l!='elem.py:problem:110' for l in lines[k]] for k in 'EIG'}; allow=lambda k,i:ok[k][m[k+'_line'][i]]
def t(name,part,i,y,remove=None):
    c=dict(cert); d=dict(c[part]); d[i]=y; c[part]=d
    try: W.wsum(m,c,allow,parts=(part,)); print('  ACCEPTED',name)
    except (AssertionError,ValueError,IndexError) as x: print('  refused:',name,type(x).__name__,str(x)[:60])
i=next(iter(cert['nonnegative'])); b=next(iter(cert['factors'])); L=cert['factors'][b]
t('negative multiplier','nonnegative',i,-1); t('float','nonnegative',i,1.0); t('refused row','nonnegative','140303',1); t('last row, no leaves','nonnegative','147774',1); t('negative index','nonnegative','-1',1); t('index too large','equalities','27630',1); t('refused block','factors','11759',[[1],[0,1]]); t('factor too small','factors',b,L[:-1]); t('unassigned line rootwords root:161','equalities','26633',1)
