# A bound on double pairs with two percent relative error

Consider positive three-context GHZ realizations of sizes $10,10,11$ over either field in any dimension, with $|sp-1|\le 1/50$ for every event of probability $p$ in size $s$. Work in any triangle-free extension of the cross-context support. Write $A,B$ for the tens and $C$ for the eleven. Use the notation of [the interval count](WIDER.md), so types in $A$ give degrees to $B,C$ in that order. Write $h=h_{bc}$ for the number of common $A$ neighbors of $b,c$ and split $S_A=S_A^0+S_A^+$, where $S_A^0$ counts nonedges $bc$ with $h=0$ and
$$
S_A^+=\sum_{b,c:\ h\ge3}\binom{h-1}2.
$$
For each unordered pair in $A$ write $m,n$ for the numbers of common neighbors in $B,C$. Let $D_A$ count double pairs ($m,n\ge2$).

**Claim.** With [the degree bound on C](FIVE.md), we have
$$
D_A\le n_{34}(A)+n_{35}(A)+\tfrac{11}6 n_{44}(A)+\tfrac12 S_A^+.
$$
The same holds with the tens exchanged.

## Local rules

By the [leaf bound](../audit30/input/inputs.md) and [simplex inequality](SIMPLEX.md), degrees out of a ten are at least three, since $0.98/10>2209/23425$. No list contains another in the same context by [the chain bound](CHAIN.md), since $2\cdot0.98/11>8/45$. The only types needed in a ten are $33,34,35,43,44,53$. Indeed, at each minimal excluded type $(i,j)=(3,6),(4,5),(5,4),(6,3)$, put $x=0.98 i/10,y=0.98 j/11,z=1-x-y$. We have $0<z<\min(x,y)$ and $0.098(1/x+1/y+1/z)>1$. Increasing either neighborhood mass increases the reciprocal sum while the residual remains positive, violating the [sector bound](../audit30/input/inputs.md).

Color the vertices in $A$ by type. Write $P$ for types $34,35$, $H$ for $44$, and $Z$ for all remaining types. Call each double pair an edge in this auxiliary graph. At a vertex $i$ the edge to $j$ specifies a rectangle
$$
R_{ij}=(N_B(i)\cap N_B(j))\times(N_C(i)\cap N_C(j)).
$$
The following rules suffice.

1. Every edge has $m=n=2$. Its unordered types are among
   $(34,34),(34,43),(34,44),(34,53),(35,43),(35,44),(35,53),(43,44),(44,44)$.
2. At a vertex in $P$, two incident rectangles overlap in at least two slots. An edge within $P$ is the only edge at either endpoint.
3. At a vertex in $H$, consider only edges to $Z$ (red, necessarily to $43$) and to $H$ (green). Two red rectangles overlap in at least two slots. If a red and green rectangle are disjoint, their $B$ projections are disjoint. Two vertices in $H$ sharing a red neighbor cannot be joined by a green edge.
4. Among the red and green rectangles at one vertex in $H$, no three are pairwise disjoint.

### Checking the rules

Run `python3 -B -S double_charge.py` from this directory. The [checker](double_charge.py) uses the [two-root matrices](MODEL.md), [fan matrices](UNIFORM.md) and [integer residual test](MODEL.md). In ten times the real Gram matrix the scaled mass $w$ of $k$ events in size $s$ satisfies $50|sw-10k|\le10k$. For pairs and triples we also bound the unmarked cell on each side by subtraction.

* Among the 232 ordered-by-type profiles from [the previous interval proof](WIDER.md), 132 integer contradictions leave rule 1. Include both orientations of every surviving pair.
* For a center with two double neighbors choose any surviving outer pair profile. On each side the triple intersection ranges from zero to two. Subtraction gives the seven nonempty-mask counts as in [the fan proof](UNIFORM.md). The product of the two triple intersections is the rectangle overlap. Test every violation of rules 2 and 3, and every disjoint pair relevant for rule 4. There are 191 exclusions by the ordinary matrix and one by the projection below. Keep all unexcluded disjoint records with their full outer pair counts and triple intersections.
* A violation of rule 4 has three green edges or one red and two green. Choose one surviving disjoint record for each outer pair, modulo permutations preserving types. On each side choose the fourfold intersection from zero to two and the number seeing all leaves but missing the center from zero to four. Subtract to obtain exact masks of decreasing size, discarding negative counts and totals exceeding the context size. Four exclusions by the ordinary matrix and one by projection suffice.

For the projected tests use an unscaled Gram matrix. For each nonempty cell $M$ with nonempty mask, let $Q_M$ project onto the span of its event vectors. Beside the state, marks $f_i$ and cell sums $Q_M\psi$, include $Q_M f_i$ for each incident mark. An absent mark projects to zero. Products between different cells on the same side or between opposite cells sharing a mark vanish by orthogonality or triangle-freeness. For $x,y$ the state or marks, $(x,Q_M y)=(Q_M x,Q_M y)$ in real products. These identities give all extra substitutions, including projection norms. The state equations at each mark follow by summing cell vectors on either side. An unexcluded record is used only as a possibility.

## Charging the edges

Charge one unit per edge to its endpoint in $P$ when available, resolving a tie arbitrarily. Otherwise charge a red edge to its endpoint in $H$ and split a green edge equally. At each center and slot $(b,c)$ let $k$ be the number of charged rectangles covering the slot, counting a green rectangle once at each end. Give the center an allowance of $(k-1)_+/2$ at that slot, except that a vertex in $H$ with no red rectangle there receives $(k-1)_+/6$. Vertices in $Z$ receive no allowance.

At a vertex in $P$ all rectangles after the first add at least two repeated slots by rule 2. Thus the charge less the allowance is at most one.

At a vertex in $H$ with at least one red edge, repeated red slots cover all but one red charge by rule 3. Every green rectangle meeting a red slot adds allowance at least $1/2$. Let $b$ green rectangles miss all red slots. These use only the two complementary $B$ positions to the first red rectangle, hence at most eight slots. They intersect pairwise by rule 4, hence overlap in at least two slots since their $B$ projections coincide. Their total repeated slots are at least $\max(0,2b-2,4b-8)$. The net charge they add is at most
$$
b/2-\max(0,2b-2,4b-8)/6\le 5/6
$$
for integer $b\ge0$. This gives the bound $11/6$.

If there are only $b$ green rectangles, they occupy at most sixteen slots. Repeated slots number at least $b-2$, since deleting at most one rectangle per repetition leaves pairwise disjoint rectangles, at most two by rule 4. Thus the net charge is at most $b/2-\max(0,b-2,4b-16)/6\le11/6$.

It remains to bound the allowance at one slot. Only its $h\le4$ common neighbors can contribute. If $h\le2$ there is no allowance. Otherwise we show a total at most $1/2$ for three vertices and $3/2$ for four.

* If $p\ge1$ vertices belong to $P$, their total is at most $p(h-p-1)_+/2$, since any edge within $P$ has isolated endpoints in the edge graph apart from that edge. Vertices in $H$ ignore edges to $P$. The only possible further contribution is from the other three vertices when $h=4,p=1$, at most $1/2$ by the next case.
* Without $P$, let $z$ count vertices in $Z$. For $h=3,z=0$ each contributes at most $1/6$. For $z\ge1$ at most one vertex in $H$ contributes, since two sharing a red neighbor cannot be joined. This gives at most $1/2$.
* For $h=4,z=0$ the total is at most $4\cdot2/6$. For $z=1$ the $s$ vertices joined to the single vertex in $Z$ cannot be joined among themselves. The total is at most $s(3-s)/2+(3-s)/6\le4/3$. For $z=2$ the two vertices in $H$ either are not joined, contributing at most $1/2$ each, or are joined and have disjoint red neighbor lists, again giving at most one in total. For $z\ge3$ at most one vertex contributes, at most one.

Summing gives the claim. In fact one may subtract from the bound every vertex in $P$ with no incident double pair. For example, on the smaller interval of [the degree-two result](C_DOUBLETONS.md), this saves at least $2r_A$, with $r_A$ as below. One may also subtract $\max(0,11/6-a-b/2)$ per vertex in $H$ with $a$ red and $b$ green edges, by using its actual charge when smaller.

## Signed count

Let $r_A$ count events in $C$ of degree two towards $A$, $t_A=n_{53}(A)$, $v=|E(A,C)|-30$, $w=|E(B,C)|-30$. Write $F_A$ for the number of pairs with $m=n=0$ and $N_A$ for the sum of $n-1$ over $m=0,n\ge2$ and $m-1$ over $n=0,m\ge2$. The [same double count](WIDER.md) gives
$$
D_A+F_A-N_A=1+w+n_{44}(A)+S_A-r_A-t_B.
$$
Indeed degree two adds one to $\binom d2-3d+6$, degree five out of $C$ is excluded, and all double edges contribute one. Since $v=n_{34}(A)+2n_{35}(A)+n_{44}(A)$,
$$
1+w-v+n_{35}(A)+n_{44}(A)/6+S_A^0+S_A^+/2+N_A\le r_A+t_B+F_A.
$$
Adding the inequality with $A,B$ exchanged cancels $w-v$. Thus even with two percent errors, any solution must pay the constant two and all displayed nonnegative terms from degree-two events, type $53$, or pairs missing both lists.
