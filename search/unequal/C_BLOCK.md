# A degree-two event and a second marked pair

Use the [far-pair setting](FAR_FIFTY.md), with relative errors at
most $1/50$, in either field and every dimension.

**Claim.** If $c\in C$ has precisely two neighbors $x,y$ in $A$, then

* no other member of $C$ has degree two towards $A$,
* there is no far pair in $A$,
* if $x,y$ both have type $33$ and $S_A=0$, there is no double
  pair of types $34,43$ in $A$.

The assertions also hold with the tens exchanged.

By [the degree-two lemma](C_DEGREE.md) the types of $x,y$ lie in
$\{33,34\}$. Their common counts in $B,C$ are $(0,1)$, with $c$
their sole common neighbor. Neither can meet a far or a double partner.
The endpoints of a second degree-two direction to $A$ must avoid $x,y$.
For far pairs in $A$, 19 [two-root tests](WIDER.md) on the six possible
types leave only $33,33$ and $33,34$. Thus the other pair $z,w$ in each
of the three assertions must be disjoint from $x,y$.

| Second pair | Types up to order | Common counts |
| --- | --- | --- |
| Neighbors of another degree-two event | $33,33$ or $33,34$ or $34,34$ | $(0,1)$ |
| Far pair | $33,33$ or $33,34$ | $(0,0)$ |
| Double pair when $x,y$ have type $33$ and $S_A=0$ | $34,43$ | $(2,2)$ |

Use the same matrices, bits and mass bounds as [for far pairs](FAR_FIFTY.md).
The $C$ cell of mask 3 consists of $c$ alone. Always impose
$(f_x+f_y,f_c)=p_c$, with real parts understood. For a second degree-two
event $c'$ the $C$ cell of mask 12 must contain it alone. Impose
$(f_z+f_w,f_{c'})=p_{c'}$ in this case as well.

First add a third mark $z$ of any needed type. Let $r,t$ be the two
pairs of common counts with $x,y$, respectively. Each count is less
than the smaller degree by [noncontainment](CHAIN.md). Exclude a far
or double relation to either endpoint. On one side let $p,q,d$ denote
the degrees of $x,y,z$, reuse $r,t$ for their individual components,
and take $o=0$ on $B$ and $o=1$ on $C$. The mask counts in increasing
order are
$$
(p-o-r,q-o-t,o,d-r-t,r,t,0).
$$
Discard negative counts and totals exceeding the context size.
Of 225 triple tests, 179 have integer contradictions. Keep every
remaining record, restoring both orders of $x,y$ when their types agree.

Now combine two surviving triples, one for $z$ and one for $w$. In
a context of size $s$ let $e$ denote the degree of $w$ and $u,v$ its
common counts with $x,y$. Let $H$ be the common count of $z,w$.
Outside the $o$ events meeting both $x,y$, the counts split as follows.

| Region | Size | Sees $z$ | Sees $w$ | Sees both |
| --- | ---: | ---: | ---: | ---: |
| Sees $x$ only among the first pair | $p-o$ | $r$ | $u$ | $i$ |
| Sees $y$ only among the first pair | $q-o$ | $t$ | $v$ | $j$ |
| Sees neither | $s-p-q+o$ | $d-r-t$ | $e-u-v$ | $H-i-j$ |

Run $0\le i\le\min(r,u)$ and $0\le j\le\min(t,v)$. Obtain exact
masks by subtracting intersections and using inclusion-exclusion.
Retain nonnegative counts, requiring mask 12 in $C$ for a second
degree-two direction. In the last case in the first table, a mask
in $B$ and one in $C$ sharing three bits would force $S_A>0$, so
omit those profiles there only.

Sort types within each pair, and order the two pairs by types when
both arise from degree-two events. At fixed types a lexicographically
least $(r,t,u,v)$ cannot decrease under any permitted exchange within
a pair. The exchange of $x,y$ acts on both triples simultaneously.
These reductions give 169 tests for a second degree-two event, 272
for a far pair and 44 for a $34,43$ double pair. Each gives a strict
contradiction.

Run `python3 -B -S c_block.py` to check [the integer certificates](c_block.json.gz)
by the [residual rule](MODEL.md). No graph enumeration is used.
