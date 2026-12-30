# Opposite sixes between the tens must be adjacent

In a maximal triangle-free extension at $(10,10,11)$ with all directed
degrees at least three, let $X$ and $L$ be the sets of events of the
two tens $A$ and $B$ respectively with degree six into the opposite
ten. **Every pair in $X\times L$ is an edge of the extension**.
Consequently their triples of neighbors in the eleven $T$ are
disjoint across the two sides. Within either side two such triples
intersect in at most one position. No restriction on probabilities
beyond positivity, field or dimension is needed.

## Two common neighbors

Write $x\in X$, $b\in L$, $U=B\setminus N_B(x)$,
$V=A\setminus N_A(b)$, $Y=N_T(x)$ and $Z=N_T(b)$. Both $U,V$
have size four and both $Y,Z$ have size three by
[the preceding result](SIX_ACROSS.md). The $B$-lists of $Y$ are
distinct subsets of $U$ of size at least three. Any two determine
$U$ by union, proving the same-side assertion by distinctness of the
lists in $A$. As before, distinctness follows by
[merging](SIX_ACROSS.md#eleven-partitions).

Suppose $x,b$ are nonadjacent. Then $b\in U$, so at least two
members of $Y$ see $b$. If $Y=Z$, each member of $V$ sees at least
two of $Y$ by the analogous argument. Choose $y\in Y$ missing some
$b'\in U$. Such a $y$ exists by distinctness. A common neighbor of
$y,b'$ in $A$ must belong to $V$ and thus sees another member of
$Y$, which sees $b'$. This gives a triangle, contradicting maximality
of a triangle-free extension. Hence
$$
Y=\{p,q,r\},\qquad Z=\{p,q,u\}.
$$
We have $N_B(r)=U\setminus\{b\}$ and $N_A(u)=V\setminus\{x\}$.

## Two forms of the shared lists

By maximality a strict list inclusion on one side reverses on the
other, strictly by distinctness. Among $p,q$, two size-three lists
are incomparable. A size-four list contains the other list. Thus the
only possibilities, after relabeling, are these.

| Case | $N_A(p)$ | $N_A(q)$ | $N_B(p)$ | $N_B(q)$ |
| --- | --- | --- | --- | --- |
| Triples | $x,a_*,a_p$ | $x,a_*,a_q$ | $b,b_*,b_p$ | $b,b_*,b_q$ |
| Full | $x,a_*,a_p$ | $V$ | $U$ | $b,b_*,b_q$ |

Here $V=\{x,a_*,a_p,a_q\}$ and $U=\{b,b_*,b_p,b_q\}$.
In the full case $a_p$ sees both $p,q$, as does $b_q$.

An event of $V$ seeing both $p,q$ misses $U$ and hence sees $r$.
An event seeing just one of $p,q$ sees precisely the unique member
of $U$ missed by that one, since missing it too would force both
contacts. It therefore misses $r$. The same descriptions hold after
exchanging $U,V$ and $r,u$. In particular the entire edge set on
$V\times U$ is $a_q b_p$ and, in the triples case only, $a_p b_q$.

## Seven integer certificates

Group $T$ into $p,q,r,u$ separately and the other seven together.
Keep the four members of each of $U,V$ separate. Use the contacts
above and all contacts of $x,b$. For the full case the six remaining
members of each ten stay together. This gives one contradiction.

In the triples case let $D$ be the $i$ members of $A\setminus V$
seeing $r$. They see exactly $b$ in $U$. The other $6-i$ form a
separate group. Since $r$ sees just $x,a_*$ in $V$, we have $i\ge1$.
Only the group of $6-i$ can see $b_*$, so $i\le3$, with all three
contacts forced if $i=3$. Use the analogous split of $B\setminus U$
by incidence with $u$, of sizes $j,6-j$. By exchanging the tens
we have only $1\le i\le j\le3$. All six choices give contradictions.

Use the [grouped Gram proof](SEVEN_SHADOW.md#verification) with
coordinate bound ten. In the triples case average under exchange
of $p,q$ and their indices. For $(i,j)=(1,1)$ or
$(3,3)$ also exchange the two tens and simultaneously exchange
$p,q$ and $r,u$, carrying the indices with them. Use only this
latter symmetry in the full case. The $(2,2)$ test deliberately
keeps the two tens distinct to retain more Gram directions.
All permutations are of the grouping. The realization can be
asymmetric.

Run `python3 -B -S six_opposed.py`. The [checker](six_opposed.py)
replays [the seven certificates](six_opposed.json.gz). Optional
regeneration uses `python3 -B six_opposed.py --generate`.

Run `python3 -B -S audit_opposed.py` for the
[separate reconstruction](audit_opposed.py) of the contacts and
possible degrees. It checks all 93,583 ordered pairs of allowed
columns and the scalar and matrix conditions as in the
[preceding audit](SIX_ACROSS.md#verification), permitting the exchange
of the tens. Two integer expansions agree on every residual
coefficient. The largest upper bound is $-702785606541910606$.
