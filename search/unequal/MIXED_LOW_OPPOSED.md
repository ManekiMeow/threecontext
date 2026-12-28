# Singletons between two tens all point the same way

**Theorem.** In any positive GHZ realization with tens $A,T$, at most
one event among the twenty has just one neighbor in the opposite ten.
The third context can have any size and any probabilities. This extends
[Theorem 3.116w](../../exclusions/79-opposed.md) and holds over either field,
in any dimension and in every triangle-free extension.

A singleton in $A$ costs at least $1-9/25=16/25$ in the unit deficit,
so there is at most one in that direction. Suppose $x\in A,X\in T$
see only $Y\in T,v\in A$ respectively. Singletons cannot be reciprocal,
so all four marks are distinct. Write
$L=N_C(Y), R=N_C(v)$ in the remaining context $C$.

If $L\cap R$ is empty, add the contact $Yv$ if absent. Otherwise this
contact is forbidden. Complete the lists of $x,X$ in $C$ to the
complements of $L,R$ respectively. This preserves triangle freedom
because the singleton edges are unchanged. In particular these
steps work for the actual support, without assuming maximality.

In the resulting extension take $i=d_A(Y)\le j=d_T(v)$, exchanging
the tens if necessary. Both degrees are at least three since
[all other rows of a ten with a singleton](../../exclusions/45-leaf-edge.md)
have degree at least three in that direction. Both are at most five
by the [reverse argument](MIXED_LOW.md#two-opposite-singletons)
using the reflection floor.

Apply the same [coupled test](mixed_low.py) as in the
[two-ten degree bound](MIXED_LOW.md) with one change. The three
groups $L-R,R-L,L\cap R$ now have unrestricted sizes, omitting
the intersection in the disjoint case. As before use no count on the
group outside $L\cup R$. Only whether $L,R$ intersect and the
two reverse degrees are required. The six pairs $3\le i\le j\le5$
in each of the two cases all give strict contradictions.

Run **python3 -B -S mixed_low_opposed.py** for the [integer
check](mixed_low_opposed.py) of the [twelve certificates](mixed_low_opposed.json.gz).
Optional regeneration uses **python3 -B mixed_low_opposed.py --generate**.
