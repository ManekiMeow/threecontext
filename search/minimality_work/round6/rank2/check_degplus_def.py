import numpy as np
def deficiency_n(D,c):
    """max over D-independent I (empty allowed) of c(I) - c(N_D(I)); n <= 14."""
    n=len(c); N=[sum(1<<b for b in range(n) if D[a,b]) for a in range(n)]
    m=np.zeros(1<<n); nb=np.zeros(1<<n,dtype=np.int64)
    for s in range(1,1<<n):
        l=s&-s; i=l.bit_length()-1; m[s]=m[s^l]+c[i]; nb[s]=nb[s^l]|N[i]
    s=np.arange(1<<n); ok=(nb&s)==0
    return float((m[s[ok]]-m[nb[ok]]).max())
