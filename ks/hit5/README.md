# Three further bases at degree fifteen

**Theorem (computer-assisted).** Let $G$ prescribe orthogonality on four disjoint covers of size $d$. Suppose no allowed transversal through $x$ hits three additional
$d$-cliques. If $x$ has at most 15 allowed neighbours, then
$$
 D/r>d+1/154 .
$$
Here projections have common rank $r$ in dimension $D$ and only
prescribed orthogonalities need be respected.

## Making all probe identities exact

Write $s=D-dr$ and suppose $154s\le r$. Use the four covers
$A,B,C,D_0$, the last containing $x$, and the three specified
cliques $T_l$. Write $J_R$ for the unused projection of each of these
seven rows, of rank $s$. In the range of $P_x$ choose a unit vector
$u$ satisfying
$$
 J_Ru=0\text{ for all rows }R,\qquad
 J_RP_yu=0\text{ for every allowed neighbour }y\text{ and row }R .
$$
For the first set of equations $R=D_0$ is automatic. The total
codimension is at most $(6+7\cdot15)s=111s<r$.

Among the other three covers call $y$ active if $P_yu\ne0$, and two vertices in contact if their
projections have nonzero product. All active vertices of $A,B,C$
are allowed neighbours of $x$. Every probe from the [four-coordinate test](../hit4/README.md) or the test below is a sum of $P_yu$ over such vertices.
Consequently projecting the probes onto a row and summing their
Gram matrices gives their exact full Gram matrix, for each of the
seven rows. The arguments use only orthogonal projections and unit
vectors. If any of $A,B,C$ has at most four active vertices the
[four-coordinate test](../hit4/gap.md) gives a transversal. Use
only active vertices for this test and pad with zero projections.
A row containing all active vertices of a cover can be replaced
by a cover, since it is automatic for such a transversal. Thus each has five, accounting
for all 15 allowed neighbours. If an additional clique contains $x$
or all five active vertices of a cover, it is automatic for every
allowed transversal through $x$. The [two-clique bound](../hit/degree.md) already gives
$\delta=D/r-d>41/1469>1/154$ in that case.

## Tests on one cover

Fix the five active vertices $a_i$ of $A$. Use the [four-coordinate construction](../hit4/README.md) with five $q_i=P_{a_i}u$ and the same sixteen
$\beta_m,\gamma_m$. The labels $I_l$ are the nonempty sets of indices $i$ for which $a_i$ is missing from row $l$. Call an active vertex high if it has at least two
memberships in the $T_l$.

The original Gram constraints apply directly. For an additional
constraint fix $i$ and put $k=|\{l:i\in I_l\}|$. For an integer
$0\le h\le k/2$, collect active vertices seeing $a_i$ from $B$
with at least $h$ memberships and from $C$ with at least $k-h$.
All their projections are mutually orthogonal. Indeed neither side
can carry a membership already on $a_i$. A contacting pair would
have disjoint memberships and hence cover all $k$ missing labels.
This would give a transversal. Thus the probe Gram matrix minus
the contributions of the collected vertices is positive semidefinite.

In the stronger tests, split $B,C,D_0$ into groups $G$ by exact
membership and by activity, including $x$ as the unique active
vertex of $D_0$. Introduce the Gram matrix of
$$
 z_{G,i}=P_Gq_i .
$$
Zero vectors can be dropped, including those forbidden by a common
membership with $a_i$. Within each cover the products are the
known projected Gram entries for equal groups and zero otherwise.
Products between different covers sharing a membership vanish.
For active $B,C$ groups at **the same index** $i$, they also
vanish if the group memberships together with those of $a_i$
cover all three labels. Every nonzero summand would supply all
contacts for the forbidden transversal.

For each $i$, summing $z_{G,i}$ over a cover gives $q_i$. When
$i\in I_l$, summing over the groups carrying label $l$ also gives
$q_i$, because every contribution of $A$ to this row is orthogonal
to $q_i$. Summing over $i$ gives $P_Gu$, hence $\beta_m$ or
$\gamma_m$ for an active group of $B$ or $C$ of membership $m$,
and zero for an inactive group. Test these identities against the
$z_{G,i}$. Inner products with the original probes are already
known from the projected Gram matrices. Thus the only additional
variables are inner products of $z_{G,i}$ from different covers,
all bounded by one in absolute value. By exchange of $B,C$ the
Gram matrix splits into the sum vectors together with the $D_0$
vectors, and the difference vectors divided by $\sqrt2$.

## Covering the cases

There are 110 patterns up to permutation of the five indices and
the three slots with at least two high vertices of $A$. The tests
exclude 108 outright. The other two, 03071f and 030f17, have
exactly two high vertices and neither has all three labels.
This applies independently to each cover. Thus every cover has
at most two high vertices, and any cover with a triple has only
one. It follows that $B,C$ together omit some high membership mask
among $3,5,6,7$. Otherwise the cover containing a triple has room
for just one high vertex and the other for two, too few for all
four masks. Four tests per exceptional pattern omit the missing
mask among **active** types only. They rule out both patterns,
so at most one vertex per cover is high.

## Counting high vertices

Use the [original degree model](../hit/degree.md) at the full intersection projection
$W$ of the root with the six other row spans. It contains $u$,
so retains all fifteen vertices and at most three are high.
For $q=\operatorname{rank}W\ge r-6s$ this gives
$N=15r/q$, $g=s/q$, and high trace at most $N/5$.
The integer certificate `high3.xz` gives
$$
 2(N+8g)>1253/40 .
$$
Indeed, the moment limit 16 is valid for both the stored test
with 30 as the constant term and the adjusted test. Raising 30 to $30+53/40$
gives a strict integer upper bound after scaling by forty,
$$
 40(-9522283389584267019)+53(7173141917229427712)
 =-714813970211012024 .
$$
Consequently $1200r+640s>1253q\ge1253(r-6s)$, or
$\delta>53/8158>1/154$, a contradiction.

## Verification

Run `python3 -I ks/hit5/check.py` and `python3 -I ks/hit5/count.py`
from the repository root. They use the Python standard library. The
first replays 116 [integer residual checks](../hit4/README.md#integer-verification),
including the eight tests that omit one high mask. The second verifies
the aggregate count. The [optional generator](build.py) uses NumPy,
SciPy, SCS, CVXPY and Clarabel. Invoke it from a new empty directory
while keeping the project source tree intact.
