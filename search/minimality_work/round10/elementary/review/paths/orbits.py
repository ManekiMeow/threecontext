"""list of the pair types of the stored model: every representative with all its images under exchange of the two roots / of the two unused contexts.
writes out/types.txt with lines: orbit dest edge c00 c01 c02 c10 c11 c12 c20 c21 c22   (counts[context][only i, only j, both])"""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
def images(name):
    c,ed,n=name; out=set(); dest=c[1]; swap=lambda n:tuple((b,a,m) for a,b,m in n)
    for flip in (0,1):
        q=swap(n) if flip else n
        if flip and dest: q=(q[1],q[0],q[2])
        for ex in ((0,1) if not dest else (0,)): out.add((c,ed,(q[0],q[2],q[1]) if ex else q))
    return out
if __name__=='__main__':
    M=Model(); allow={int(a) for a in open(SCR+'/elem/keep_two_mid_three.txt').read().split()}; own={}; k=Counter()
    with open('out/types.txt','w') as f:
        for o,q in enumerate(sorted(M.reps)):
            im=images(q); assert not im&set(own); own.update({a:o for a in im}); k[q[0][1],bool(q[1])]+=1; k['kept',q[0][1],bool(q[1])]+=M.ids[q,'r'] in allow
            for c,ed,n in im: f.write('%d %d %d '%(o,c[1],bool(ed))+' '.join(str(v) for t in n for v in t)+' %d\n'%(M.ids[q,'r'] in allow))
    print(len(M.reps),'orbits',len(own),'types',dict(k))
