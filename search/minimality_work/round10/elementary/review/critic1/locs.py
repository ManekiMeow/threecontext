from cover0 import *
M=Model()
for part,txt in P.items():
    for x in txt.split('\n'):
        k,l=x.split(' ',1); R=M.rows(k,l); r=R[min(7,len(R)-1)]
        print(part,k,l,len(R),{a:b for a,b in r.loc.items() if len(str(b))<160})
