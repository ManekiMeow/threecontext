"""coverage: which rows had a nonzero value in the comparison, by shape.  usage: shapes.py RESULT.pkl ..."""
import sys; from compare import *; import expected as EX
items=rows_with_keys(); seen=np.zeros(len(items),bool); names=[]; dev=defaultdict(float); num=Counter()
for f in sys.argv[1:]:
    z=pickle.load(open(f,'rb'))
    if len(z)==2: seen|=z[1]; print('with',f); continue      # result of forced.py
    n,s,t,c,_=z; names+=n; seen|=s
    for k,v in t.items(): dev[k]=max(dev[k],v)
    num.update(c)
print('configurations',len(names),'of these from the bench generator with a leaf',sum(n.startswith('leaf') for n in names),'stored',sum(n.startswith('graphs') for n in names),'walks',sum(n.startswith('npz') for n in names))
low=lambda d:tuple(d) in ((1,2),(2,1))
def shape(key,ks):
    n=Dm.KEY[key]; k=ks[0]
    if n in('c46','c47','c49','c62'):
        t=k if n in('c46','c47') else k[0]; (dd,com),(d,e,c)=t; r=rev; out=[]
        out.append('d=e' if d==e else 'd=rev e' if d==r(e) else 'other degrees'); out.append('n=m' if c[0]==c[1] else 'n!=m'); out.append('common in none' if not any(c) else 'common in both' if all(c) else 'common in one')
        if c[0]==c[1] and tuple(sorted((r(d),r(e))))==tuple(sorted((d,e))): out.append('fixed by exchange of contexts')
        if min(d+e)==1: out.append('with a leaf')
        return ', '.join(out),any(map(low,(d,e)))
    if n in('d43','d48','d51','d52','p18','p26'): d,h=k[:2]; return ', '.join(['d=h' if d==h else 'd!=h']+(['leaf'] if min(d+h)==1 else [])),low(d) or low(h)
    if n in('d63','d70','d71','v32','v57'): return ('d=(k,k)' if k==rev(k) else 'd=(k,l)')+(', leaf' if min(k)==1 else ''),low(k)
    if n in('v48','v49'): d=k[0]; return ('d=(k,k)' if d==rev(d) else 'd=(k,l)')+', sector %d'%k[1],low(d)
    if n=='p50': return ('d=(k,k)' if k[0]==rev(k[0]) else 'd=(k,l)')+(', neighbours' if k[1] else ', rest'),low(k[0])
    return 'global',False
pos=0
for key in MINE:
    m=M.count[key]; T,S,L=Counter(),Counter(),[]
    for q in range(pos,pos+m):
        s,imp=shape(key,items[q][2]); T[s]+=1; S[s]+=bool(seen[q])
        if not seen[q]: L.append((imp,items[q][2][0]))
    print('\n%s %s: %d rows, %d met with a nonzero value, %d tests, largest relative deviation %.1e'%(*key,m,int(seen[pos:pos+m].sum()),num[key],dev[key])); print('   ',';  '.join('%s %d/%d'%(s,S[s],T[s]) for s in sorted(T)))
    if L: print('    never met: %d, of these %d with the class (1,2); others e.g. %s'%(len(L),sum(i for i,_ in L),[k for i,k in L if not i][:4]))
    pos+=m
