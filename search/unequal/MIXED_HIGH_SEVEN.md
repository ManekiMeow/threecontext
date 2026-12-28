# A degree seven leaves room for at most one six

**Theorem.** In any positive $(10,10,11)$ GHZ realization write $A,B$
for the two tens. For every triangle-free extension,
$$
\boxed{\sum_{x\in A}(d_B(x)-5)_+\le3.}
$$
This holds in every dimension over either field. The orientation may be
reversed. The [four-unit bound](MIXED_HIGH_TENS.md) still applies when
high degrees towards the eleven and the other ten are counted together.

Indeed, degrees [at most seven](MIXED_HIGH_DOUBLE.md), the
[at most one seven](TWO_SEVENS.md) bound and the
[at most three large rows](MIXED_HIGH_SIX.md) result reduce the claim
to excluding three marked rows $x,y,z$ with degrees $7,6,6$ into $B$.
Extend to maximality. Those three degrees must remain the same by
the first two bounds. Write $C$ for the eleven.

## Two local counts

Mark $x,y,z$ by bits $1,2,4$. An event in either other context has
mask equal to the exact subset of these marks it sees. The respective
pair intersections in $B$ have sizes $i,j,k$, with $3\le i\le j\le5$
and $2\le k\le5$, allowing exchange of $y,z$. The triple size is
$0\le h\le4$ by [the common-list theorem](COMMON.md).
For masks one through seven the counts are
$$
7-i-j+h,\quad 6-i-k+h,\quad i-h,\quad
6-j-k+h,\quad j-h,\quad k-h,\quad h .
$$
Fill mask zero to ten and retain nonnegative counts.
[The projection triples](MIXED_HIGH_SIX.md#the-projection-triples)
on these marks and column cells rule out **21 of the 27** cases
using seven undisplayed rows. Six cases require more information.

For the remaining cases, separate the three columns missed by $x$.
Mark individually the members of $L=N_C(x)$. By
[expansion](SHIFTED_HALL.md), $|L|\le3$ since their $B$ neighbors
are confined to those three columns. By the
[degree mass bounds](MIXED_HIGH_TENS.md), $p_y+p_z<177/1000$.
The cap on the other seven rows implies $p_x>2/9-177/1000>1/25$,
so $|L|\ge2$ by [the leaf bound](../audit30/input/inputs.md).

Each member of $L$ thus sees a nonempty subset of three displayed
columns. The lists are distinct since merging equal lists would give
[a 30-event realization](../audit30/README.md). Together they cover
all three by maximality, and [at least one is a nonsingleton](NO_SINGLETON_COVER.md).
Take unordered families of size two or three on the seven nonempty
subsets. Identify permutations of the three missed columns preserving
their masks on the marks. There are **190** such local tests over the
six remaining profiles.

## Which contacts are determined?

For each member $v$ of $L$ the complete list in $B$ is now fixed.
The mask of $v$ is the complement in $\{x,y,z\}$ of the union of
the masks on that list. Indeed triangle freedom gives one inclusion.
If a mark outside the union missed $v$, the missing edge could
have been added, violating maximality.

All events outside $L$ in $C$ belong to four possible cells of
masks $0,2,4,6$. We use **upper bounds** on their sizes, allowing empty
cells. The bounds below are independent. There is no need to specify
the eleven-event distribution among the cells.

* The zero cell has size at most seven because the three marks in
  a ten together see at least four events of $C$ by expansion.
* Both $y$ and $z$ see at most four events of $C$ by expansion,
  since their $C$ neighbors are confined to four columns of $B$.
  For either bit in a cell mask subtract from four the number of
  members of $L$ already carrying that bit.
* For mask $t$, usable $B$ columns are precisely those not forbidden
  by having a bit in common with $t$. If their masks do not jointly
  contain all the bits missing from $t$, the cell must be empty by
  maximality. If there are $s$ usable columns, the cell size is at
  most $2^s-1$ since the lists are distinct and nonempty.

Use the remaining $B$ columns grouped by their marked masks.
Intersecting masks across $B,C$ forbid a contact. For the individual
members of $L$ use all their specified contacts and noncontacts.
Other contacts are optional, including between the seven undisplayed
$A$ rows and any opposite group.

## The final Gram test

For each group take its sum $f_i$ of state-weighted vectors and the
three columns $P_h f_i$ with $P_h$ the full projections onto $A,B,C$.
One column is $f_i$ itself. Use real parts after projection.

* Products with the state are all $p_i=\|f_i\|^2$. Within each
  context the group sums add to the state and so do their projections
  in each slot. Distinct groups of one context are orthogonal,
  as are groups with no allowed contacts.
* Adding the same projection to the other argument does not change
  an inner product containing a projection and a bare vector. Two
  columns projected to the same third context are orthogonal if
  their source groups are completely adjacent, or if no target
  group can see both. In either case the projected supports are
  disjoint.
* Given size bound $n_i$, use $9p_i\le n_i$ and for the opposite
  projections $P_h,P_k$ use
  $8(P_h f_i,P_k f_i)\le(n_i-1)p_i$ as in the first test.
  The latter is an equality if $n_i=1$, including a possible
  empty group.
* The [single-row bounds](MIXED_HIGH_TENS.md) give
  $1000p_x\le68,\ 1000p_y,1000p_z\le91$. If a group has at most
  one or two available opposite events, sum the
  [leaf](../audit30/input/inputs.md) or [doubleton](SIMPLEX.md)
  probability bounds, giving $1000p_i\le40 n_i$ or $95n_i$.
  With no available event the group mass is zero.

Retain the Gram on the state and all triples except one group of
largest size bound per context. This principal submatrix suffices,
with sum identities imposed against every column.

## The two refined cases

The test above excludes 188 of the 190 local cases. In the two
remaining cases the counts in $B$ in order $0,\ldots,7$ are
`01121212` or `11020222`. The three members of $L$ have the three
two-element subsets of the missed columns as their lists. Those
columns have masks $(2,4,6)$ or $(0,6,6)$ respectively, so every
member of $L$ has marked mask one.

Let $(c,a,b,j)$ denote the remaining counts in $C$ in mask order
$(0,2,4,6)$. Their sum is eight. In both profiles there are two
columns of mask seven in $B$, requiring at least three members of
mask zero in $C$ by expansion. Hence $c\ge3$. Both $a,b$ are positive.
For instance $y$ has a $B$ neighbor missed by $z$, so maximality
forces that column to see some $C$ neighbor of $z$ missing $y$.
This neighbor is outside $L$. Exchange $y,z$ to assume $a\le b$,
using symmetry of both profiles and the three pairs on $L$.

* If $j=0$ both $a,b$ are at least two. A leaf at $y$ or $z$ would
  give total mass at most $(68+40+91)/1000<2/9$ on the marks.
  Thus $(4,4,4,0)$ works as a vector of **upper bounds**.
* Otherwise every mask-six member must meet the sole mask-one
  column in $B$, since this is the only possible witness for the
  missing contact with $x$. Its only other possible contact is the
  mask-zero column, available only in the second profile.
  Distinct lists give $j\le1$ or $j\le2$ respectively.
  Use $1\le a\le b\le4-j$ and $c=8-a-b-j\ge3$.

There are five and seven refinements, respectively. Use the same
Gram, with these size bounds and the complete contact between masks
six in $C$ and one in $B$.

## Verification

Run `python3 -B -S mixed_high_seven.py`. The [checker](mixed_high_seven.py)
reconstructs all three levels and verifies [integer certificates](mixed_high_seven.json.gz).
Each integer combination of equations, nonnegative terms and factored
positive semidefinite multipliers has constant plus sum of absolute
nonconstant coefficients strictly negative. All free coordinates
are products of vectors with norm at most one. Numerical solver
status plays no role.
