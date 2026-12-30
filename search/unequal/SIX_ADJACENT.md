# At most one six between the tens, counting both directions

**Result.** In a maximal triangle-free extension of a positive
$(10,10,11)$ realization over either field and in any dimension, suppose
that each event has at least three neighbors in each other context.
**Among the twenty directed degrees from one ten into the other, at
most one can be six.** Together with the [triple theorem](UNIQUE_TRIPLE.md),
at most two sixes can point into tens, with at most one starting in the
eleven. In particular three or four sixes would require at least one or
two, respectively, pointing into the eleven.

The [same-direction case](SIX_DISJOINT.md) already allows at most
one per direction. By the [opposite-direction case](SIX_OPPOSED.md)
the only remaining pair of sixes would be adjacent to each other.
We exclude it below. All degrees refer to the extension, which may
contain contacts of zero overlap.

## The two triples

Write $x\in A$, $b\in B$ for the two events, with $A,B$ the tens,
$T$ the eleven. Let $U=B\setminus N_B(x)$ and $V=A\setminus N_A(b)$.
Both have four members. As $x,b$ are adjacent,
$Y=N_T(x)$ and $Z=N_T(b)$ are disjoint. They have three members
each by the [three-neighbor result](SIX_ACROSS.md).

Each $B$-list from $Y$ lies in $U$ and has size at least three.
These lists are distinct by [merging](SIX_ACROSS.md#eleven-partitions).
They therefore omit a different position in each of $l=2$ or $3$
cases, with one full list if $l=2$. Write $U=\{u_1,u_2,u_3,u_*\}$
and let $y_i$ omit $u_i$ for $i\le l$. Use $r,V,v_i,v_*,z_i$ in the
same way on the other side. Label the tens so that $l\le r$.

Use singleton groups for $x,b$ and every member of $U,V,Y,Z$.
Group the other five events of each context together. Use all
contacts and noncontacts specified so far. The two tests
$(l,r)=(2,2),(2,3)$ both give integer contradictions.

## The last case, marked at both ends

Let $l=r=3$. The unique member of $V$ seeing all of $Z$ is $v_*$.
Mark $M=N_B(v_*)\cap U$. After permuting the $y_i,u_i$ indices
simultaneously, $M$ consists of the first $j$ indexed positions
and, if $t=1$, the position $u_*$. Use the following consequences.

* Every member of $M$ misses all of $Z$ by triangle freedom through $v_*$.
* The event $v_*$ sees $y_i$ exactly when $M\subseteq\{u_i\}$.
  Indeed, a missing contact needs a common neighbor in $B$, and
  the entire $B$-list of $y_i$ is $U\setminus\{u_i\}$.
* For $M=\varnothing$, $v_*$ sees all six events in $Y\cup Z$.
  It misses the other five by the [upper degree bound](SEVEN_SHADOW.md).

For $0\le j\le3$, $0\le t\le1$, seven tests exclude every pair
except $(1,1)$. The same exclusions apply with the two tens
exchanged. In the remaining case $v_*$ sees $u_*$ and one indexed
member of $U$, and $u_*$ sees $v_*$ and one indexed member of $V$.
The two index permutations are independent, so choose index one
on each side and impose the consequences above in both directions
at once. This tenth test also gives an integer contradiction.

## Verification

Run `python3 -B -S six_adjacent.py` to [check](six_adjacent.py)
the [ten certificates](six_adjacent.json.gz) by the
[grouped Gram test](SEVEN_SHADOW.md#verification) with coordinate
bound ten. Optional regeneration uses `python3 -B six_adjacent.py --generate`.

The first two tests average over one involution. This exchanges the
tens for $(2,2)$ and exchanges indices one and two on both sides
and the two unomitted positions of $U$ for $(2,3)$. For the marked
tests average over the two independent index permutation groups that
preserve the displayed contacts. In the final test also exchange the
tens. Retain the Gram on sums and two Grams on differences, using
an involution on each index set for the single mark, and one on the
$Y$ indices and one exchanging the tens for the double mark.
All these operations preserve necessary positivity even for an
asymmetric realization.

Run `python3 -B -S audit_adjacent.py`. The [second check](audit_adjacent.py)
reconstructs the list types and the pairs of possible marks from
the two four-sets, then reconstructs the complete, forbidden and
unspecified pairs of groups. It checks all 345,906 ordered pairs of
allowed columns, the remaining scalar and matrix conditions and two
integer residual expansions. The largest upper bound is
$-62298120003193553$.
