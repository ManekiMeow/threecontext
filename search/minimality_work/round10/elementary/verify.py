"""Exact check that the averaged model with elementary graph facts has no solution, in any dimension. Integers only.
usage: verify.py noleaf|leaf     certificates cert_noleaf.json.gz, cert_leaf.json.gz
noleaf: no event of the completed graph has exactly one neighbour in another context.   leaf: at least one event has.
The pair types are derived here from the facts (filt.ok), not read from a file."""
import sys,os,json,gzip,time; import checkE,filt
def types(s): return {next(iter(p.r)):(k,p.degree(0),p.degree(1)) for k,p in s.pairs.items() if p.r}
def keep(s,case):
    """pair types that satisfy: every s events of a context have more than s neighbours in any other context, 2 <= s <= 8 (at least s for s = 1, 9)"""
    rep={}
    for k,p in s.pairs.items():
        if p.r: rep.setdefault(next(iter(p.r)),[]).append((k,p.degree(0),p.degree(1)))
    out=set()
    for r,L in rep.items():
        good={filt.ok(k,d,e,set(range(2,9))) for k,d,e in L}; assert len(good)==1       # the same answer for all colourings of the pair
        if good=={True} and (case=='leaf' or all(1 not in d+e for _,d,e in L)): out.add(r)
    return out
if __name__=='__main__':
    t=time.time(); case=sys.argv[1]; assert case in('noleaf','leaf'); s=checkE.model(False,'leaf' if case=='leaf' else ''); K=keep(s,case); print(case,len(K),'pair types,',len(s.ids),'variables,',len(s.eq),'equations,',len(s.pos),'inequalities,',len(s.blocks),'Gram blocks','%.0fs'%(time.time()-t),flush=True)
    cert=json.loads(gzip.decompress(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),f'cert_{case}.json.gz'),'rb').read())); c,e,z=checkE.check(s,cert,K); print('used:',len(cert['equalities']),'equations,',len(cert['nonnegative']),'inequalities,',len(cert['factors']),'Gram blocks;',z,'variables vanish','%.0fs'%(time.time()-t))
    from fractions import Fraction as F; print('0 <= weighted sum <= %d + %d'%(c,e),'= %.6f of its constant'%float(F(c+e,-c))); assert c<0 and c+e<0; print('no solution')
