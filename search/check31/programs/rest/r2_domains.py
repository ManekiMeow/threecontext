"""Own check of the eight domains and of the counts X, Y, Z.
(1) records(case) against my own filter of the full catalogue, with the reason of every removed profile
(2) labelled maximal graphs of all classes: the set of families that occur, membership in the domains"""
import sys, json
from collections import Counter, defaultdict
from itertools import permutations, combinations
R="../../../unequal"; sys.path[:0]=[R,R+"/../degree30"]
import joint_five, joint_screen
CASES=["34","X","Y","Z","XY","XZ","YZ","XYZ"]
def ends(r):
    """my reading of a profile: (size of home, ((size of target, degree), ...)) of both end events"""
    o,dest,edge,c=r; out=[]
    for k,home in ((0,0),(1,dest)):
        t=[]
        for x in range(3):
            if x==home: continue
            d=c[x][k]+c[x][2]+(1 if edge and x==(dest if k==0 else 0) else 0)
            t.append((o[x],d))
        out.append((o[home],tuple(t)))
    return out
def fam(e):
    size,t=e
    if size==11: return {"X"} if any(d==5 for _,d in t) else set()
    s=set()
    for n,d in t:
        if d==5: s.add("Y" if n==11 else "Z")
    return s
full=joint_screen.screened(3,5); print("screened(3,5)",len(full))
dom={}
for case in CASES:
    want=set() if case=="34" else set(case)
    mine={r for r in full if fam(ends(r)[0])|fam(ends(r)[1])<=want}
    rec=joint_five.records(case); dom[case]=rec
    gone=mine-rec; extra=rec-mine
    # own reason: an end class (o,d) of a removed profile which lacks a partner type inside `mine` (iterated)
    left=set(mine); rounds=0
    def classes(rows):
        have=defaultdict(set)
        for r in rows:
            o,dest,edge,c=r; a=o[0]; A,B=ends(r)
            d=(A[1][0][1],A[1][1][1])   # towards o[1], o[2]
            have[o,d].add(("own" if dest==0 else "edge" if edge else "nonedge"))
        return have
    while True:
        h=classes(left)
        def ok(r):
            o,dest,edge,c=r
            for (size,t),home in zip(ends(r),(0,dest)):
                rest=[x for x in range(3) if x!=home]
                for q in (0,1):
                    oo=(o[home],o[rest[q]],o[rest[1-q]]); dd=(t[q][1],t[1-q][1])
                    if len(h[oo,dd])<3: return False
            return True
        new={r for r in left if ok(r)}; rounds+=1
        if new==left: break
        left=new
    print(f"{case:4s} own filter {len(mine):5d} records {len(rec):5d} removed {len(gone)} extra {len(extra)}; own pruning gives the same set: {left==rec}; rounds {rounds}",
          "families seen", "".join(sorted(set().union(*(fam(e) for r in rec for e in ends(r))))) or "-", "end classes with (5,5) in the eleven:", sum(e[0]==11 and all(d==5 for _,d in e[1]) for r in rec for e in ends(r)))
    if gone:
        print("     removed end classes:", dict(Counter(str(e) for r in gone for e in ends(r))) if len(gone)<40 else len(gone))
# (2) graphs
side=[range(0,10),range(10,20),range(20,31)]
def adj(line):
    E=[set() for _ in range(31)]
    for t in line.split():
        i,j=map(int,t.split("-")); E[i].add(j); E[j].add(i)
    return E
def prof(E):
    r=set()
    for q in permutations(range(3)):
        P=[set(side[k]) for k in q]; o=tuple(map(len,P))
        for i in P[0]:
            for dest in (0,1):
                for j in P[dest]:
                    if i!=j:
                        c=[]
                        for X in P:
                            Y=X-{i,j}; a=Y&E[i]; b=Y&E[j]; c.append((len(a-b),len(b-a),len(a&b)))
                        r.add((o,dest,j in E[i],tuple(c)))
    return r
import glob
T="../rows/"
lines=[l for f in sorted(glob.glob(T+"simplex/g_*.txt")) for l in open(f)]+list(open("../rows/simplex/cov.txt"))
stat=Counter(); bad=0; double=0; small=Counter()
for l in lines:
    E=adj(l); assert all(not E[i]&E[j] for i in range(31) for j in E[i])
    deg=lambda i,k: len(E[i]&set(side[k]))
    X=[i for i in side[2] if 5 in (deg(i,0),deg(i,1))]
    Y=[i for i in range(20) if deg(i,2)==5]; Z=[i for i in range(20) if deg(i,1 if i<10 else 0)==5]
    assert all(3<=deg(i,k)<=5 for i in range(31) for k in range(3) if i not in side[k])
    c=("X" if X else "")+("Y" if Y else "")+("Z" if Z else "") or "34"
    double+=bool(set(Y)&set(Z)); p=prof(E); stat[c]+=1
    if not p<=dom[c]: bad+=1; print("profile outside", c, list(p-dom[c])[:2])
    for k in CASES:
        inside = p<=dom[k]; should = set(c.replace("34",""))<=set(k.replace("34",""))
        if inside!=should: small[c,k,inside]+=1
print("graphs by exact class",dict(stat),"with a double five in a ten",double,"outside own domain",bad,"unexpected membership",dict(small))
