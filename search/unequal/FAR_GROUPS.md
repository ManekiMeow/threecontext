# A one-sided degree bound from far partners

Fix a ten-event context $A$ in an arbitrary positive three-context GHZ realization and let $B,C$ be the other two. Call a pair in $A$ **far** if it has no common neighbor in either other context. Work on the nonzero overlaps or any triangle-free extension. No minimality, symmetry, or dimension restriction is required, and the proof works over either field. All decimals below are exact.

**Result.** If $x\in A$ has $h\ge1$ far partners, then
$$
d_B(x)+h\le |B|-2.
$$
This complements the total-degree test of [Proposition 3.93a](../../exclusions/21-far-pairs.md) in one direction, with no restriction on $|C|$. The same result holds on interchanging $B,C$. More precisely,

| $h$ | Mass of $N_B(x)$ below | $p_x$ below if $d_B(x)+h=|B|-2$ |
|---:|---:|---:|
| 1 | .77 | $1/18$ |
| 2 | .62 | $1/18$ |
| 3 | .47 | $1/18$ |
| 4 | .35 | $1/30$ |
| 5 | .23 | $1/30$ |

The five rows suffice since Proposition 3.93a bounds the number of far pairs by five. That proposition applies to the actual support, and adding edges can only remove far pairs. The degree bound follows since a violation leaves at most $h+1$ nonneighbors in $B$, requiring neighbor mass at least $1-(h+1)/9$, above the second column.

**A sharper total at five far partners.** For $h=5$, there must be at least sixteen nonneighbors across $B,C$ combined. This improves the total-degree test by one for arbitrary sizes of the two opposite contexts. For $(10,10,11)$ it gives $d_B(x)+d_C(x)\le5$. In particular, if all degrees lie in $\{3,4\}$, every event in either ten has at most four far partners. An event of degree four towards the other ten with four far partners has probability below $1/30$ and is incident to every far pair in its context.

To see the last assertion and its generalization, suppose there are five far pairs in $A$. At any vertex of far degree $1\le h\le4$, the one-sided bound improves to $d_B(x)+h\le |B|-3$. Indeed write $c=p_x$, and on $A$ minus $x$ put
$$
w_i=1-9p_i-c\,1_{i\text{ far from }x}.
$$
The [far mass bound](../../exclusions/21-far-pairs.md) gives $w_i\ge0$ and their sum is $(9-h)c$. On the far graph with $x$ removed let $N'_i,d'_i$ denote neighbors and degrees. The same bound gives
$$
9w_i+\sum_{j\in N'_i} w_j\ge (1-c)d'_i.
$$
Now $q=5-h$ edges remain, so $d'_i\le q$. Summing gives
$$
c\ge\frac{2q}{2q+(9+q)(9-h)}.
$$
For $h=1,2,3,4$ the respective bounds $1/14,1/15,2/35,1/26$ all exceed the table's third column. Equality in the one-sided degree bound is therefore impossible.

## One projection inequality for any group

Use weighted event vectors $f_i$ summing to the unit state $\psi$ in each context. Write $P_A,P_B,P_C$ for the three projections onto the event spans and use real parts of Hermitian products. If $v$ sums $n$ events in one context and $P,Q$ are the projections onto the other two, then
$$
8(Pv,Qv)\le (n-1)\|v\|^2. \tag{1}
$$
In fact $2P+2Q-I$ sends each individual event unit vector to a unit vector, since its two projections are orthogonal by triangle freedom. The squared norm of the image of $v$ is at most $n\|v\|^2$ by Cauchy. Expanding it gives $\|v\|^2+8(Pv,Qv)$.

## The thirteen vectors

Write $x$ also for $f_x$, and let $U,S,T$ sum the event vectors for the far partners of $x$, its neighbors in $B$, and its neighbors in $C$ respectively. Use the unscaled real Gram matrix of
$$
\psi,x,U,S,T,\quad P_Bx,P_Cx,P_BU,P_CU,\quad P_AS,P_CS,P_AT,P_BT.
$$

* The state has norm one. The state product with $x,U,S,T$ equals the corresponding diagonal. Each projection column agrees with the unprojected column on all rows belonging to its target span, including the state.
* $U$ is orthogonal to $x,S,T$. The products of $x$ with $S,T$ are $p_x$ by the state equations. The spans of the $S$ and $T$ events are mutually orthogonal and contain $P_Bx,P_Cx$ respectively. The projected far sums $P_BU,P_CU$ avoid those respective spans. In particular $(P_Bx,P_BT)=(P_Cx,P_CS)=0$.
* For each of $x,U,\psi-x-U$ use the mass cap $n/9$ and (1), with sizes $1,h,9-h$. For the last group the product in (1) is
$$
1-2p_x-2\|U\|^2+(P_BU,P_CU)+(P_Bx,P_CU)+(P_Cx,P_BU).
$$

For the second column of the table assume $\|S\|^2$ reaches the indicated threshold. For the third column instead apply the mass cap and (1) to $\psi-S$ with $h+2$ members and assume $p_x$ reaches the threshold. Neither test uses other size data. For the total-degree bound at five far partners, suppose the combined number of nonneighbors is at most fifteen. The one-sided bound requires at least seven on each side. Interchange the sides if necessary, so the two counts are bounded above by seven and eight respectively. Use the mass cap and (1) on $\psi-S,\psi-T$ with those respective upper bounds in place of $n$. This gives one more integer contradiction.

[far_groups.py](far_groups.py) verifies the [eleven integer contradictions](far_groups.json.gz) for these tests by the residual check of [MODEL.md](MODEL.md), with coordinate bound one since all thirteen vectors have norm at most one. Run `python3 -B -S far_groups.py`.
