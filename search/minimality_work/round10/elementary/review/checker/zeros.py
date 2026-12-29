"""Zero propagation on the stored rows with my own program (closure.py), and comparison with (a) the list of types proved by hand (mytypes.py, Lemma 1), (b) the zero set of the official
program (official_<case>.pkl, written by official.py), (c) the five lines that carry no multiplier and were not assigned to a referee.      usage: zeros.py [noleaf] [leaf]"""
import collections,pickle,sys,time
import wsum as W, mytypes as T
from closure import Closure
t=time.time(); m,lines=W.load(); ids=T.load(); inv={v:k for k,v in ids.items()}; freq,_=T.frequencies(ids); name=lambda why:lines[why[0]][m[why[0]+'_line'][why[1]]] if len(why)>1 else why[0]
REFUSED={'coupled.py:apply:158','coupled.py:D:159','coupled.py:apply:163','fastcancel.py:apply:58','pencil.py:pencil:19','pencil.py:pencil:21'}
FIVE=['coupled.py:apply:132','edge_commutator.py:build:82','edge_commutator.py:build:85','edge_commutator.py:build:140','rootwords.py:root:161']; assert all(l in lines['E'] for l in FIVE) and all(any(l in lines[k] for k in 'EIG') for l in REFUSED)
for l in FIVE: i=(m['E_line']==lines['E'].index(l)).nonzero()[0]; print(l,len(i),'rows, of these without any term',int((m['E_p'][i]==m['E_p'][i+1]).sum()))
for case in sys.argv[1:] or ('noleaf','leaf'):
    ok={v for v,k in freq.items() if T.occurs(k,case,False)}; mine={v for v,k in freq.items() if T.occurs(k,case)}; official=set(pickle.load(open(f'official_{case}.pkl','rb'))['zero']); res=pickle.load(open(f'res_{case}.pkl','rb')); c=-res[0]; D={}
    for full in (True,False):
        C=Closure(m,lines,lambda k,l:l not in REFUSED and (full or l not in FIVE) and (case=='leaf' or l!='elem.py:problem:110'),set(freq)|{0}); C.run([(v,('list of types',)) for v in freq if v not in ok]); first=len(C.dead)
        if case=='leaf': s=W.wsum(m,W.certificate(case)['counting'],parts=('equalities','nonnegative')); live={j:v for j,v in s.items() if j not in C.dead}; assert all(j in freq and v<0 for j,v in live.items()); C.run([(j,('counting part',)) for j in live])
        gone={frozenset(T.degrees(k)) for v,k in freq.items() if k[1] and v in C.dead}; C.run([(v,('edge type does not occur',)) for q,v in ids.items() if q[:2]==('four','edge_comm') and frozenset(q[2:4]) in gone and v not in C.dead])
        D[full]=C.dead; print(case,'all permitted rows   ' if full else 'without the five lines','zeros before counting',first,'after',len(C.dead),'types left',sum(v not in C.dead for v in ok),'%.0fs'%(time.time()-t),flush=True)
    print('   equal to the official zero set',set(D[True])==official,'| types left = Lemma 1 with all rules',{v for v in ok if v not in D[True]}==mine)
    rows=collections.Counter(D[True][v] for v in ok if v in D[True]); by=collections.Counter()
    for w,n in rows.items(): by[name(w)]+=n
    print('   the types excluded by rules come from',len(rows),'rows',dict(by))
    print('   zeros that need the five lines (variable, line, coefficient/|constant|):',[(inv[j],name(D[True][j]),round(res.get(j,0)/c,1)) for j in D[True] if j not in D[False]])
