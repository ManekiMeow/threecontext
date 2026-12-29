"""Statistics of 10+10+10 graphs, the averaged model restricted to visible pair types, and the fast graph search (price6.cpp)."""
import os,sys,subprocess; from cg import *; from hull import target_full
HERE=os.path.dirname(os.path.abspath(__file__)); bc=int.bit_count; EDGE=('edge',)
U=lambda t:tuple(sorted(t))
def fk(k): g=Gr.__new__(Gr); g.n=[list(r) for r in k]; return g
def counts(k):
    """events per degree type ('t',a,b), same-context pairs per pair of common-neighbour counts ('s',b,c), cross non-edges per number of common neighbours ('n',m), edges"""
    q=defaultdict(int)
    for v in range(30):
        X=v//10; Y,Z=[x for x in range(3) if x!=X]; q[('t',)+U((bc(k[v][Y]),bc(k[v][Z])))]+=1
        for w in range(v+1,30):
            if w//10==X: q[('s',)+U((bc(k[v][Y]&k[w][Y]),bc(k[v][Z]&k[w][Z])))]+=1
            elif k[v][w//10]>>(w%10)&1: q[EDGE]+=1
            else: R=3-X-w//10; q[('n',bc(k[v][R]&k[w][R]))]+=1
    return q
def irregular(q): return sum(x for n,x in q.items() if n[0]=='s' and (n[2]>1 or n[1]==n[2]==0))
def stat(key,v):
    n=key[2]
    if key[0]==(0,0): return [(('s',)+U((n[1][2],n[2][2])),135),(('t',)+U(v[1]),30)]
    return [(EDGE,300)] if key[1] else [(('n',n[2][2]),300)]
def visible(d,thr):
    """class variables with weight above 2*thr in one of the two relaxed points; all of them if thr<0"""
    P=d['pairs']
    if thr<0: return {i for v in P.values() for i in v[0]}
    mass={}
    for b in 'AB':
        q,r=target_full(S+f'runs/d19_{b}.npz',b); iv={i:k for k,i in q['ids'].items()}
        for k,(f,_,_) in q['pairs'].items():
            for i,z in f.items(): mass[iv[i]]=max(mass.get(iv[i],0),0)+z*r[i]*(135 if k[0]==(0,0) else 300)
    return {d['ids'][k] for k,m in mass.items() if m>2*thr}
class Model:
    """the averaged model with every pair type outside the visible ones set to zero"""
    def __init__(s,kind,thr):
        d=s.d=pickle.load(open(kind+'.pkl','rb')); P=s.P=d['pairs']; use=s.use=visible(d,thr); inv={i:k for k,i in d['ids'].items()}
        prof=lambda key:isinstance(key[0],tuple) and len(key[0])==3 and isinstance(key[0][0],tuple); present={inv[i][0] for i in use}; zero=s.zero={i for k,i in d['ids'].items() if prof(k) and k[0] not in present}
        sub=lambda row:{i:c for i,c in row.items() if c and i not in zero}
        eq=[sub(r) for r in d['eq']]; ch=True
        while ch:
            ch=False; new=[]
            for r in eq:
                u=[i for i in r if i]
                if len(u)==1 and not r.get(0): zero.add(u[0]); ch=True
                elif u: new.append(r)
            if ch: eq=[sub(r) for r in new]
        pos=[]; blocks=[]; seen=set()
        for r in d['pos']:
            r=sub(r)
            if any(r): pos.append(r)
        for b in d['blocks']:
            B=[[sub(x) for x in row] for row in b]; keep=[i for i in range(len(B)) if any(B[i][j] for j in range(len(B)))]
            if not keep: continue
            B=[[B[i][j] for j in keep] for i in keep]; key=str(B)
            if key not in seen: seen.add(key); (pos.append(B[0][0]) if len(B)==1 else blocks.append(B))
        s.eq,s.pos,s.blocks=eq,pos,blocks; s.row=defaultdict(dict)
        for k,v in P.items():
            for i,z in v[0].items():
                if i not in zero:
                    for n,m in stat(k,v): s.row[n][i]=s.row[n].get(i,0)+m*z
    def edges(s,lo,hi):
        E=s.row[EDGE]
        if lo==hi: s.eq.append({**{i:c/lo for i,c in E.items()},0:-1.}); return
        if lo>0: s.pos.append({**{i:c/lo for i,c in E.items()},0:-1.})
        if hi<300: s.pos.append({**{i:-c/hi for i,c in E.items()},0:1.})
    def independent(s):
        kp=select_equations([{(-1 if i==0 else i):c for i,c in r.items()} for r in s.eq]); s.eq=[s.eq[i] for i in kp]
def tables(path,P,f,bound,present,big,qw=0.,lo=0,hi=300,imax=135):
    """input of price6: functional f, value -big for statistics that the model does not contain, quadratic penalty outside the edge window"""
    val=lambda n:f.get(n,0) if n in present else -big
    with open(path,'w') as o:
        for a in range(11):
            for b in range(a,11): o.write(f"T {a} {b} {val(('t',a,b)):.15g}\nS {a} {b} {val(('s',a,b)):.15g}\n")
        for m in range(11): o.write(f"N {m} {val(('n',m)):.15g}\n")
        o.write(f"E {f.get(EDGE,0):.15g}\nB {bound:.15g}\nL 1\nQ {qw:.6g} {lo} {hi}\nI {imax} {big:.6g}\n")
        for k,v in P.items():
            if v[0]:
                n=k[2]
                if k[0]==(0,0): o.write('s %d\n'%int(''.join(map(str,n[1]+n[2]))))
                else: e=int(bool(k[1])); o.write('c %d\n'%(e*100000+n[0][1]*10000+n[1][0]*1000+n[2][0]*100+n[2][1]*10+n[2][2]))
def write_graphs(path,keys): open(path,'w').write(''.join(' '.join(str(c) for r in k for c in r)+'\n' for k in keys))
def read_graphs(path):
    """graphs.txt: thirty events, each with three bit masks in hexadecimal"""
    return [tuple(tuple(int(x,16) for x in v.split(',')) for v in l.split()) for l in open(path) if l.strip()]
def fast(tab,st,seeds,secs,limit,scale):
    ps=[subprocess.Popen(['./price6',tab,st,str(s),str(secs),str(limit),str(scale)],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True) for s in seeds]; out=[]; msg=[]
    for p in ps:
        o,e=p.communicate(); msg.append(e.strip())
        for l in o.splitlines(): q=l.split(); x=list(map(int,q[1:])); out.append((float(q[0]),tuple(tuple(x[3*v:3*v+3]) for v in range(30))))
    return sorted(out,key=lambda t:-t[0]),msg
def symmetric(mode,tab,seeds,secs,limit,scale):
    """annealing among graphs with a symmetry of prime order; mode 'T' for tables(), 'F' for functionals of the full pair types"""
    ps=[subprocess.Popen(['./symsearch',mode,tab,str(s),str(secs),str(scale),str(limit)],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True) for s in seeds]; out=[]
    for p in ps:
        for l in p.communicate()[0].splitlines(): q=l.split(' # ')[0].split(); x=list(map(int,q[1:])); out.append((float(q[0]),tuple(tuple(x[3*v:3*v+3]) for v in range(30))))
    return sorted(out,key=lambda t:-t[0])
