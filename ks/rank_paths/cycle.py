"""Check the global class argument for a single three-cycle of the covers."""
for p in (1801,1933,2089,2281,2341,3457):
    H={pow(j,6,p) for j in range(1,p)}
    k=len(H)
    counts={}
    missing={}
    offsets=set(range(1,p))
    while offsets:
        d=min(offsets)
        offsets.difference_update((d*r)%p for r in H)
        S=H&{(d+r)%p for r in H}
        counts[d]=len(S)
        missing[d]=p-len({(x+y)%p for x in S for y in H})
    nmin=1+(k*k-3*k+3*max(counts.values())-1)//(3*max(counts.values()))
    print(p, k, max(counts.values()), nmin, max(missing.values()))
    assert min(counts.values())>0
    assert (4*nmin>p and 3*max(missing.values())<nmin and p%3)
