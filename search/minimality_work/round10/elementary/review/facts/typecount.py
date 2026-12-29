"""Number of pair types (orbits) when strict expansion is assumed only for some sizes: the counts quoted in conditions.txt, B.6."""
import typelist
def orbit(k):
    c,edge,n=k; f=lambda t:(t[1],t[0],t[2]); L=[n,(n[0],n[2],n[1]),(n[0],f(n[1]),f(n[2])),(n[0],f(n[2]),f(n[1]))] if c==(0,0) else [n,(f(n[1]),f(n[0]),f(n[2]))]; return min((c,edge,x) for x in L)
def leaf(k): c,edge,n=k; return any(n[a][s]+n[a][2]+int(bool(edge) and c[1-s]==a)==1 for s in (0,1) for a in range(3) if a!=c[s])
for name,strict in (('2..8',range(2,9)),('none',()),('all but 3,7',(2,4,5,6,8)),('all but 4,5,6',(2,3,7,8)),('all but 3..7',(2,8)),('all but 2,8',range(3,8))):
    typelist.exp=lambda m,n,S=set(strict):m==0 or (n>m if m in S else n>=m); o={orbit(k) for k in typelist.mine()}; print('strict expansion for s in',name,':',len(o),'types, without leaves',sum(not leaf(k) for k in o))
