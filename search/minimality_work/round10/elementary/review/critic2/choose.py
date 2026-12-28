"""graphs that contain the pair types of the rows not met so far: greedy choice among the graphs that the part types found (types/g*.txt); the types of a graph are computed with my own function of graphtypes.py"""
import glob,pickle,sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); from bench import *; from mytypes import names
R='/tmp/claude-0/s/787916103361/scratchpad/review/'
M=Model(); LIST=names(True)
def edge(d,h): return ((0,1),((0,1),),((0,h[0]-1,0),(d[0]-1,0,0),(d[1],h[1],0)))
def types_of(n):
    if n==1: return None
    if isinstance(n[0],tuple) and len(n[0])==3: return n[0]
    if n[0]=='energy': return ((0,1),((0,1),),n[1])
    if n[:2] in (('d19','square'),('d19','half_product'),('four','edge4'),('four','marked_energy')): return edge(*n[2])
    if n[:2] in (('four','edge2'),('four','edge_comm')): return edge(n[2],n[3])
seen={}
for g in glob.glob('seen_*.pkl'):
    for l,v in pickle.load(open(g,'rb')).items(): k,file,n=l.split()[:3]; seen.setdefault((k,file+'.py',n),set()).update(v)
need=[]
for (k,l),n in M.lines().items():
    q=(k,l.split(':')[0],l.split(':')[2])
    if q not in seen or l.startswith('elem.py:profile') or l.endswith('apply:71'): continue
    for r in M.rows(k,l):
        if r.index in seen[q]: continue
        F=[e for row in r.form for e in row] if k=='G' else [r.form]; T={types_of(x) for e in F for x in M.names(e)}&LIST
        if T: need.append((l,r.index,frozenset(T)))
print('rows to meet',len(need),flush=True)
def typeset(a):
    k=a.astype(int); S=set(); c=[k[:,10*x:10*x+10]@k[:,10*x:10*x+10].T for x in range(3)]; d=[k[:,10*x:10*x+10].sum(1) for x in range(3)]
    for i in range(30):
        for j in range(30):
            if i==j: continue
            A,B=i//10,j//10
            for o in ([(A,x,3-A-x) for x in range(3) if x!=A] if A==B else [(A,B,3-A-B)]): S.add(((0,int(A!=B)),((0,1),) if a[i,j] else (),tuple((int(d[x][i]-c[x][i,j]-(a[i,j] and x==B)),int(d[x][j]-c[x][i,j]-(a[i,j] and x==A)),int(c[x][i,j])) for x in o)))
    return S
pool=[]; t=time.time() if 'time' in globals() else 0
for f in ('g1','g2','g3','g_noleaf','g_walk1','g_walk2'):
    for w in open(R+'types/%s.txt'%f):
        w=w.split()
        if len(w)>=30: a=np.array([[bool(int(m,16)>>y&1) for y in range(30)] for m in w[:30]]); 
        else: continue
        if (a==a.T).all(): pool.append((f,a,typeset(a)))     # the last line of g_noleaf.txt is cut off
print('graphs',len(pool),'types',len(set().union(*(p[2] for p in pool))),'in the list',len(set().union(*(p[2] for p in pool))&LIST),flush=True)
hit={}
for n,(l,i,T) in enumerate(need):
    for x in T: hit.setdefault(x,set()).add(n)
sets=[set().union(*(hit.get(x,()) for x in p[2])) for p in pool]; left=set(range(len(need))); out=[]
while left and len(out)<int(sys.argv[1]):
    b=max(range(len(pool)),key=lambda k:len(sets[k]&left)); g=sets[b]&left
    if not g: break
    left-=g; out.append(pool[b]); 
print('chosen',len(out),Counter(p[0] for p in out),'rows left',len(left),Counter(need[n][0] for n in left).most_common(8))
pickle.dump([p[1] for p in out],open('chosen.pkl','wb'))
c=Counter(); ex={}
for n,(l,i,T) in enumerate(need):
    if any(n in s for s in sets): c[l]+=1; ex.setdefault(l,[]).append(i)
print('unmet although a graph contains one of its types:',sum(c.values()),dict(c))
for l,I in ex.items():
    k={'capacity:82':'I','capacity:83':'G'}.get(l.split('.py:')[1]) or ('I' if any(r.index in I for r in M.rows('I',l)) else 'G') if False else None
    for k in 'IG':
        R=[r for r in M.rows(k,l) if r.index in I] if (k,l) in M.lines() else []
        if R: print(k,l,[{a:(b if len(str(b))<60 else str(b)[:60]) for a,b in r.loc.items() if len(str(b))<200} for r in R[:3]])
