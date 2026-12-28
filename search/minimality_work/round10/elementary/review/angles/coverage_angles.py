"""Merge the outputs of numeric.py and list what was never tested with a nonzero value.   usage: coverage_angles.py num_*.pkl"""
import sys,pickle; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review/angles')
from bench import *
from numeric import LINES,ptype
hit=Counter(); used={}; bad=0; worst=Counter(); leaf=0
for f in sys.argv[1:]:
    z=pickle.load(open(f,'rb')); hit.update(z['hit']); bad+=len(z['bad'])
    for n,D in z['used']: used[n]=D
    for k,v in z['worst'].items(): worst[k]=max(worst[k],v)
M=Model(); allow={int(x) for x in open(SCR+'/elem/keep_two_mid_three.txt').read().split()}
D=set(d for v in used.values() for d in v); allD=sorted({q[2] for q in M.ids if q[:2]==('four','diag')})
print('configurations',len(used),'with a leaf',sum(any(1 in d for d in v) for v in used.values()),'from graphs.txt',sum(n.startswith('graphs.txt') for n in used),'from graphs2.txt',sum(n.startswith('graphs2') for n in used),'own graphs',sum('.pkl' in n for n in used),'random seeds',sum(n.startswith('seed') for n in used),'deviations',bad)
print('degree classes met',len(D),'of',len(allD),'never met',sorted(set(allD)-D))
rep={}
for q in M.reps:
    c,e,n=q; s=lambda z:(z[1],z[0],z[2])
    for k in ([(c,e,n),(c,e,tuple(map(s,n))),(c,e,(n[0],n[2],n[1])),(c,e,tuple(map(s,(n[0],n[2],n[1]))))] if c[1]==0 else [q,(c,e,(s(n[1]),s(n[0]),s(n[2])))]): rep[k]=q
def key_of(txt):
    import re
    m=re.match(r'pair colours=(.*) edges=(.*) counts=(.*)$',txt); return tuple(eval(z) for z in m.groups())
for ln in LINES:
    R=M.rows(*ln); un=[r for r in R if (ln[0],ln[1],r.index) not in hit]; t='%s %-28s rows %5d  tested with nonzero value %5d  largest deviation %.1e'%(ln[0],ln[1],len(R),len(R)-len(un),worst[ln])
    if ln[1].split(':')[-1] in('96','108','110','112','114'):
        rel=[r for r in R if M.ids[rep[key_of(r.loc['p'])],'r'] in allow]; ur=[r for r in rel if (ln[0],ln[1],r.index) not in hit]; t+='   rows whose type is in the final list %d, untested %d'%(len(rel),len(ur))
        sh=Counter(); sn=Counter()
        for r in R:
            l=r.loc; s=('dest %d'%l['dest'],'flip' if l['flip'] else '-','selfdual' if l['selfdual'] else '-','d=e' if l['d']==l['e'] else '-','leaf' if 1 in l['d']+l['e'] else '-','common '+('B' if l['n'] and not l['dest'] else 'C' if l['n'] else '')+('C' if l['m'] else '')); sh[s]+=1; sn[s]+=(ln[0],ln[1],r.index) in hit
        print(t); [print('        shape',s,'rows',v,'tested',sn[s]) for s,v in sorted(sh.items())]
        ex=[(r.loc['d'],r.loc['e'],(r.loc['n'],r.loc['m']),'dest %d'%r.loc['dest']) for r in ur]; print('        untested types of the final list:',ex[:12],'...' if len(ex)>12 else '')
    else:
        print(t); 
        if un: print('        untested:',sorted({(r.loc.get('d'),r.loc.get('dest')) if ':115' in ln[1] else r.loc.get('d') for r in un},key=str))
