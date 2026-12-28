"""which ordered degree classes occur in the stored graphs and in random ones"""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.dont_write_bytecode=True
from bench import *; import time
C=Counter(); G=Counter(); t=time.time(); ex={}
def deg(a):
    D=set()
    for i in range(30):
        A=i//10; d=tuple(int(a[i,10*c:10*c+10].sum()) for c in range(3) if c!=A); D|={tuple(sorted(d))}
    return D
n=0
for f,N in (('graphs.txt',434),('graphs2.txt',163)):
    for k in range(N):
        try: a=adjacency(k,file=f)
        except AssertionError: continue
        n+=1
        for d in deg(a): C[d]+=1; ex.setdefault(d,(f,k))
print('stored',n,sorted(C.items())); print(ex)
C2=Counter(); ex2={}; k=0
while time.time()-t<80:
    try: a=adjacency(k,leaf=[None,True][k%2],tries=3000)
    except ValueError: k+=1; continue
    for d in deg(a): C2[d]+=1; ex2.setdefault(d,k)
    k+=1
print('random',k,sorted(C2.items())); print(ex2)
