"""which group of partners belongs to each column of the blocks incidence_projection.py:build_degree:102.  A group is (min(2,common neighbours in B), min(2,common in C), degrees of the partner).
The order is the order of first occurrence of the pair types with first degree h; it is checked against the names of the variables in the diagonal entry.  writes columns.pkl"""
import os,sys; os.chdir(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.dont_write_bytecode=True
from bench import *; from itertools import product
D=sorted((a,b) for a in range(1,10) for b in range(1,10) if a+b<=10 and max(a,b)>1); c=(0,0)
def images(n):
    """ordered pair types equivalent to n: exchange of the two events (flip) and of the contexts B, C"""
    out=[]
    for flip in (0,1):
        for ex in (0,1):
            a=(0,2,1) if ex else (0,1,2); out.append((flip,ex,tuple(tuple(n[b][(3-t if flip and t!=3 else t)-1] for t in (1,2,3)) for b in a)))
    return out
def deg(n,i): return tuple(n[a][i]+n[a][2] for a in (1,2))
def group(n): return (min(2,n[1][2]),min(2,n[2][2]),deg(n,1))
pairs={}
for d,e in product(D,D):
    opt=[[(l-m,r-m,m) for m in range(min(l,r)+1) if l+r-m<=10] for l,r in zip(d,e)]
    for x in product(*opt):
        n=((0,0,0),)+x
        if n in pairs or not elem.Elem.possible(None,c,(),n,d,e) or not (n[1][0]*n[2][1] or n[1][1]*n[2][0]): continue
        for flip,ex,q in images(n):
            if q not in pairs: pairs[q]=n
if __name__=='__main__':
    M=Model(); out={}; types=Counter(); bad=0; amb=0
    for r in M.rows('G','incidence_projection.py:build_degree:102'):
        h=r.loc['h']; cols=list(dict.fromkeys(group(q) for q in pairs if deg(q,0)==h)); assert len(cols)==len(r.form)-9,(h,len(cols),len(r.form)); out[h]=cols
        for k,g in enumerate(cols,9):
            want=Counter()                                      # 9 p_j summed over the ordered types of the group: canonical variable with its coefficient
            for q,rep in pairs.items():
                if deg(q,0)==h and group(q)==g:
                    f=[(fl,ex) for fl,ex,z in images(rep) if z==q]; want[((0,0),(),rep),1-min(fl for fl,_ in f)]+=9      # not flipped: the partner is the second event of the canonical type (variable 1)
            got=M.names(r.form[k][k]); alt=Counter()
            tot=lambda t:Counter({a:sum(v for (b,s),v in t.items() if b==a) for a in {b for b,s in t}})
            if dict(want)!=got:
                amb+=1
                if tot(want)!=tot({(a,s):v for (a,s),v in got.items()}): bad+=1; print('column',h,g,want,got)
            types[h]+=1
    pickle.dump(out,open('columns.pkl','wb')); print('blocks',len(out),'columns',sum(map(len,out.values())),'ordered types',len(pairs),'canonical',len(set(pairs.values())),'diagonals that differ in the choice of the symmetric variable',amb,'wrong',bad)
