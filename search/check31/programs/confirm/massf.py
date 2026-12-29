import sys,subprocess
from math import factorial,comb
from collections import Counter,defaultdict
from itertools import product
def N(n,k):
    st={(0,)*k+(n,):1}          # st[s] = columns with remaining demand s
    for _ in range(n):
        new=defaultdict(int)
        for s,w in st.items():
            for t in product(*(range(min(k,s[d])+1) for d in range(1,k+1))):
                if sum(t)!=k: continue
                m=w; z=list(s)
                for d,x in enumerate(t,1): m*=comb(s[d],x); z[d]-=x; z[d-1]+=x
                new[tuple(z)]+=m
        st=new
    return st[(n,)+(0,)*k]
for k,f in ((3,'../rows/floors/reg3_twins.txt'),(4,'../tens/reg4_all.txt')):
    out=subprocess.run(['./aut',f,str(k)],capture_output=True,text=True,timeout=90).stdout.split('\n'); A=Counter(int(l[2:]) for l in out if l.startswith('a '))
    tot=0
    for a,c in A.items(): q,r=divmod(factorial(10)**2,a); assert r==0; tot+=q*c
    print(k,out[-2],'| sum of 10!^2/|Aut| =',tot,'| labelled matrices by own recursion =',N(10,k),'| equal:',tot==N(10,k),flush=True)
print('small checks',[N(n,3) for n in range(3,8)],[N(n,4) for n in range(4,8)])
