"""bench.py stores int(c) for every coefficient c.  Is anything lost?  Partial models (a few degree classes; the complete one is not built) are made by the official elem.problem and every
coefficient is tested: type int.  Lists the code lines that were seen, so that one can compare with the lines of the complete model."""
import sys,time,json,resource; import official as O
D=[tuple(map(int,x.split(','))) for x in sys.argv[1:]]; D=sorted(set(D)|{d[::-1] for d in D}); t=time.time(); s=O.elem.problem(D,False,'leaf' if any(min(d)==1 for d in D) else ''); print('classes',D,'rows',len(s.eq),len(s.pos),len(s.blocks),'%.0fs'%(time.time()-t),flush=True)
n=0; bad=set(); seen=set()
def test(f,l):
    global n
    for j,c in f.items():
        n+=1
        if type(c) is not int or type(j) is not int: bad.add((l,type(c).__name__,type(j).__name__))
for k,L in (('E',s.eq),('I',s.pos),('G',s.blocks)):
    for f,tag in zip(L,L.tags):
        l=O.elem.line(tag); seen.add((k,l))
        if k!='G': test(f,l)
        else:
            for a,r in enumerate(f):
                for c,e in enumerate(r): test(e,l); assert e==f[c][a]
lines=json.load(open('model.json')); every={(k,l) for k in 'EIG' for l in lines[k]}; print('coefficients',n,'not int:',sorted(bad) or 'none','| lines seen',len(seen),'of',len(every),'| missing',sorted(every-seen),'| new',sorted(seen-every),'%.0fs'%(time.time()-t),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB')
