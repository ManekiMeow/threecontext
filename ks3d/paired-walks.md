# Joining two implication paths at one pole

Use [§92](one-per-path.md). The contradictory component $J$
has survivor pairs $i,j$. Write $c=\cos d_i$, $B_j=F_jG_j$
with the split factors of [§94](three-copies.md). On the
untranslated copy $I=[0,d_i]$ start $L_i$ at zero, so $R_i$
has angle $\pi+d_i$. For a subset $S$ of its interior cuts
write $F(S)$ for its subdivided cosine product divided by $c$.
The full set gives $F_i$ and $F(\varnothing)=1$.

**Lemma 96.1.** If the untranslated copy has a single split
with just one pair of $J$ on that line, then
$$
 1\le c^2 F_i G_i^2 B_j^2 .
$$
This saves a factor $F_i$ over simply multiplying the two
endpoint bounds of §77. It works irrespective of which of the
four endpoints are available in [§95](two-pair-target.md).

More generally the same inequality holds if the two paths
below reach the same pole pair at a common cut. Otherwise
there are subsets $S_L,S_R$ with
$$
 1\le c^2 F(S_L) F(S_R) G_i^2 B_j^2 ,
$$
whose intersection can consist only of cuts with at least
two pairs of $J$ on their line.

## Orienting the walks

For each endpoint of $i$ take a simple implication path to
its complement inside $J$. As in [§77](winding-pairs.md)
view it as a walk of contacts alternating with pair passages,
omitting the final pair passage. A contact has weight the
cosine of its short projective angle. A pair passage has
weight the **reciprocal** cosine. Thus the product of weights
is the square of the starting height. No internal pair is
$i$, and $j$ occurs at most twice.

Lift each step to the short arc on the oriented circle, then
keep a continuous real angle along the walk. At each contact
or pair passage this reverses the sign relative to the actual
representatives, since their projected inner product is negative.
Consequently after a complete implication the lifted direction
is the actual one. The final contact returns to the negative
of the starting direction.

Reversing the walk, if needed, is valid by contraposition.
Take the first walk from $0$ to $N\pi$ and the second from
$\pi+d_i$ to $\pi+d_i-M\pi$ with $N,M$ positive odd integers.
Let $S_L$ consist of cuts visited as vertices on $[0,d_i]$
in the first lift. Define $S_R$ by the analogous visits on
$[\pi,\pi+d_i]$ in the second, subtracting $\pi$. Interior
visits can only be to pole pairs. At such a cut a walk
meeting the pair by a contact goes across the pair at the
same projective line.

## The cost of the complementary arc

Each walk must traverse the complement of the untranslated
copy on the projective circle an odd number of times across
each gap, counting traversals in both senses. This part of
its weight is at most $cG_i B_j$.

Indeed the middle copy costs $cG_i$. With zero, one or two
passages at $j$, the two copies of $j$ together contribute
at most $c_j^2 B_j,G_j,B_j$, respectively. With one passage
one may skip the untranslated copy in the contact product,
and with two the contacts still cover it by parity. All
other gaps have factors at most one. This argument uses
subdivision of the contact arcs at the indicated boundaries.
No arc outside a pair passage has a factor greater than one.

On the indicated lift of $I$, each walk must cross the
entire interval by contacts. Subdivide there only at its
boundaries and the cuts actually visited on that lift.
This gives the further factors $cF(S_L)$ and $cF(S_R)$.
Since $H_{L_i}^2H_{R_i}^2=c^2$, multiplication proves the
second inequality.

## A common cut

Suppose the two walks visit the same pole pair at $s$ and
$\pi+s$, respectively. Stop each prefix **after** passage
through this pair. The reached members are opposite in
projection, hence mates with reciprocal heights. By
telescoping, each prefix has weight the starting height
divided by the reached height. Thus their product is $c$
and the product of the two remaining suffix weights is
also $c$.

Each suffix still traverses the complementary arc with odd
parity, by its lifted endpoints. Together they also traverse
$[s,d_i]$ and $[0,s]$ by contacts, contributing at most
$cF_i$. We obtain
$$
 c\le (cG_i B_j)^2 cF_i .
$$
This proves the stronger inequality. If there is just one
split with a single pair, either this argument applies or
at least one of $S_L,S_R$ is empty. The lemma follows.

**Corollary 96.2.** With two splits the one on the
untranslated copy must have at least two pole pairs in $J$.
Indeed §93 places the splits on opposite copies at the same
survivor, so $B_j=1$. For a single pair at the untranslated
cut the lemma would give
$$
 1\le c^2 F_i G_i^2\le(1+c)^3/(8c)<1
$$
by $1/3<c<1$ from §94.
