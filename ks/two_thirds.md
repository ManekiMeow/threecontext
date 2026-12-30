# Every four-cover KS set has a support strictly below two thirds

**Theorem.** Suppose four orthonormal bases in complex dimension $d$
have at most $s$ zero entries per row of every transition, with
$d\ge3s$. Their union admits a KS colouring. In particular a four-cover
KS set must have a ray seeing **strictly fewer than $2d/3$** members
of some other cover.

This concerns the actual zero pattern. A graph prescribing only some
of the zeros need not satisfy the same upper bound on the number of zeros
in a realization. For $d=6$ the [support-three argument](support3/README.md)
and this theorem give an alternative to the SAT step. In $d=9$, the
[endpoint argument](support9/README.md) shows that the minimum support
of any KS example would be four or five.

By [§5.1](../RESULTS.md) it suffices to treat disjoint covers. Write
*contact* for nonzero overlap. A transversal takes one ray per cover
with all six contacts. Call a contained basis a blocker if at least
one transversal misses it. Every blocker is mixed and has at most $s$
rays in each cover, by looking from a ray of a different piece.
There cannot be three pairwise disjoint blockers. The other $d$ rays
would have projector sum $I$ and thus be a basis. Every transversal
would then hit each basis of this partition exactly once.

## What happens at a contact that cannot extend

For $d>3s$ every contact between covers extends to a transversal. Choose
from a third cover avoiding at most $2s$ zeros and from the last
avoiding at most $3s$. Suppose now that $d=3s$ and $xy$ does not
extend. The common neighbours of $x,y$ in each of the two remaining
covers number at least $s$. These two sets must be orthogonal to
one another. Hence each has **exactly $s$** rays, and its members
see every ray outside the opposite set in the opposite cover.
Both $x,y$ have exactly $2s$ contacts in each remaining cover.

Every ray $x$ lies on some transversal. Indeed, otherwise every contact
from $x$ fails to extend, and $x$ has $2s$ neighbours in each of the
other covers $A,B,C$. Fix a neighbour $y$ in $A$. Partition the
neighbours in $B$ into $B_0$ seeing $y$ and $B_1$ missing it, and
likewise form $C_0,C_1$. All four sizes equal $s$.
Since $B_0\perp C_0$, every ray of $B_0$ sees all of $C_1$.
For any $z\in C_1$, the contact $xz$ also fails to extend. Its
$s$ common neighbours in $B$ are already accounted for by $B_0$,
so $B_1\perp C_1$. Write $P_S$ for projection onto an orthogonal
set $S$. The two expansions of $x$ now give
$$
 P_{B_0}x=P_{C_1}x .
$$
Indeed $P_{B_0}x-P_{C_1}x=P_{C_0}x-P_{B_1}x$, and the two sides
are orthogonal. But $y$ misses $B_1$ and $C_1$, so $y\perp x$,
a contradiction.

## Intersecting blockers have many rays in common

Two intersecting blockers share rays in at least two covers. Otherwise
a shared ray would miss at least $2(d-s)>3s$ distinct rays across the
three other covers. Consequently the union has at most $s$ rays in
each cover, by using a shared ray elsewhere. The intersection has size
at least $2d-4s>d/2$. Thus intersection is transitive on blockers.
There are at most two classes because three disjoint blockers are
impossible.

For a class let $U$ be its union and $S$ its common intersection. Then
$$
 |U\cap A|\le s\quad\text{for each cover }A,\qquad
 |S|\ge 2d-|U|\ge 2d-4s .
$$
For the middle inequality fix one member $L$. Every ray in $L$
omitted by any other member belongs to the span of $U\setminus L$,
by expansion in the other member. Thus at most $|U|-d$ rays of
$L$ can be omitted. For the first assertion add members one at a
time. Suppose the bounds hold so far. The new member meets $L$ in
at least $2d-4s$ rays, so at least $3d-8s\ge s$ rays are common
to the enlarged class. If these occur in two or more covers they
bound the union by $s$ in each cover as before. If they lie in one
cover, they already fill its maximum piece of size $s$ in every
member, and bound the other three pieces of the union by orthogonality.
This proves the induction.

With no blockers any transversal suffices. If there is just one class, any transversal through one of its common
rays gives a colouring. If there are two classes, write $V,T$ for
the union and intersection of the second. For $d>3s$ the sizes
$|S|+|T|>d$ guarantee a contact between them. It extends, proving
the theorem in this range.

## Two classes when $d=3s$

The unions $U,V$ are disjoint. We first record a consequence of
nonextension. Fix $x\in T$ and consider the rays of $S$ seeing $x$,
grouped in the three other covers $A,B,C$. Suppose none of these
contacts extends, as otherwise we have a colouring.

If $y\in A$ and $y'\in B$ are two such rays, their common-neighbour
sets with $x$ in $C$ coincide. Indeed every common $C$-neighbour
of $x,y$ misses exactly the $s$ common $B$-neighbours of $x,y$.
Since $y'\perp y$, that $C$-neighbour sees $y'$. Both sets have size $s$.
Thus whenever both groups are nonempty all their rays induce the
same set in $C$.

If all three groups are nonempty, we obtain an $s$-set in each of
$A,B,C$. They are pairwise orthogonal by applying nonextension to
a ray of the third group each time. Together they are a basis, disjoint
from $V$ since all see $x$, and disjoint from $U$ since each sees
some ray of $S$. This basis and one blocker from each class form
three disjoint bases. As observed above every transversal hits all
three, a contradiction.

If the first class is a single basis $S=U$, expand $x$ in it.
One nonempty group would give at most $s$ contacts in that cover
instead of at least $2s$. With just two nonempty groups the expansion
would give $x$ at most $s$ contacts in the third cover, by the
coincidence just proved. Thus a singleton class is impossible, also
after exchanging the two classes.

Finally suppose both classes have at least two members. Number the
covers by $i$ and use subscripts for their pieces. Define
$$
 u_i=s-|U_i|,\qquad u=\sum_i u_i=4s-|U| ,
$$
and similarly $v_i,v$ for $V$. We have the strict estimate
$$
 |S_i|\ge u-u_i+1.
$$
In fact the union outside $S$ lies in $S^\perp$, of dimension at
most $|U|-d=s-u$. If $|U_i\setminus S_i|=s-u$, these rays span
$S^\perp$. A ray of $U\setminus S$ from another cover would have
at most $s$ contacts in cover $i$, impossible. Such a ray exists
since two distinct bases cannot differ only within a single
orthonormal cover. Hence $|U_i\setminus S_i|\le s-u-1$, as claimed.

Exchange the classes so that $u\ge v$. Choose $j$ maximizing
$u_j+v_j$ and take $x\in T_j$, possible by the same strict
estimate for $T_j$. For $i\ne j$ we have
$2(u_i+v_i)\le u+v\le 2u$. Consequently
$$
 |S_i|\ge u-u_i+1>v_i .
$$
Since $x$ already misses all $s-v_i$ members of $V_i$, it sees
some ray of $S_i$ in each of the three other covers. This is precisely
the three-group case excluded above. ∎
