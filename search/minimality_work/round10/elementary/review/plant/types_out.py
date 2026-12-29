import sys; sys.path.insert(0,'..'); from bench import *; import glob
M=Model(); allow={int(a) for a in open(SCR+'/elem/keep_two_mid_three.txt').read().split()}; seen=set()
for f in glob.glob('../cov_*.pkl'): seen|=pickle.load(open(f,'rb'))[0]
rep={}
for q in M.reps:
    if (q,'r') in M.ids: rep.setdefault(M.ids[q,'r'],q)
miss=[r for r in sorted(rep) if r in allow and r not in seen]; print(len(rep),len(allow),len(miss),file=sys.stderr)
for r in (miss if sys.argv[1]=='missing' else sorted(allow)): q=rep[r]; print(r,q[0][1],int(bool(q[1])),*[x for z in q[2] for x in z])
