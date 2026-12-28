"""Union of the runs of witness.py: which rows were never met with a nonzero term, and why"""
import sys,glob; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *; import own; from collections import Counter
M=Model(); seen=set(); hit=None
files=sorted(glob.glob('witness_*.pkl'))
for f in files:
    s,h=pickle.load(open(f,'rb')); seen|=s; hit=h if hit is None else {k:hit[k]|h[k] for k in h}
LIST={int(x) for x in open(SCR+'/elem/keep_two_mid_three.txt').read().split()}; CNT={int(x) for x in open(SCR+'/elem/supp_two_mid_three.txt').read().split()}
print(len(files),'runs; types met',len(seen),', in the list',len(seen&LIST),'of',len(LIST),'; not met, but not excluded by counting either',len(CNT-seen)); sm=lambda d:tuple(sorted(d))
can={sm(d) for r in seen for d in own.degrees(M.inv[r][0])}; print('classes met',sorted(can))
for kl,h in hit.items():
    R=M.rows(*kl); no=[r for r,b in zip(R,h) if not b]; why=Counter()
    for n,(r,b) in enumerate(zip(R,h)):
        if b: continue
        F=[r.form] if kl[0]!='G' else [e for x in r.form for e in x]
        T={M.inv[i][0] for f in F for i in f if i and isinstance(M.inv[i][0],tuple)}|{t for f in F for i in f if i and M.inv[i][0]=='energy' for t in M.reps if t[1] and t[2]==M.inv[i][1]}
        t={M.ids[q,'r'] for q in T if (q,'r') in M.ids}
        if not t&LIST: why['every type in the row is excluded by the list']+=1
        elif not t&CNT: why['every type in the row is in the list but excluded by counting']+=1
        else: why['contains an open type']+=1
    print(*kl,'rows',len(R),'met',int(h.sum()),'not met',len(no),dict(why))
