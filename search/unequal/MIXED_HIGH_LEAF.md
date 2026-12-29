# A singleton followed by a doubleton out of a ten

**Theorem.** In any positive three-context GHZ realization, let $x$ be
an event of a ten $A$. If $x$ sees only $q$ in $T$, and $q$ sees exactly
two events in $B$, then
$$
p_x<1/40.
$$
Both $T$ and $B$ can have arbitrary size. This holds in every dimension
over the reals or complexes and in every triangle-free extension.

**Consequences for two tens.** Suppose any two contexts have size ten.
By [the one-fortieth floor](TT_HIGH_MINOR.md), a singleton step from
either ten must always be followed by at least three onward contacts.
Here [the consecutive-singleton theorem](NO_CONSECUTIVE.md) excludes
one onward contact.

In particular, when $A$ and $T$ are tens, every $x$ of $A$ misses at
least **three** events in $B$. Indeed, if $x$ misses at most two,
its $T$-neighbours see only those two in $B$. By [strict
expansion](SHIFTED_HALL.md) two events of $T$ would see at least three.
Thus $x$ has only one $T$-neighbour and the preceding result applies.
This excludes degree nine or more from **either ten to the eleven**
at 31 events.

For the other direction of interest, a degree eight from one ten into
the other ten at 31 events now requires exactly two neighbours in the
eleven. By [the non-singleton-cover theorem](NO_SINGLETON_COVER.md)
one must see both missed columns. All lists into that ten are distinct,
since otherwise merging two events of the eleven
would contradict [the 30-event exclusion](../audit30/README.md).
Hence the only other possible lists are the two singletons. Three
neighbours are impossible by [strict expansion](SHIFTED_HALL.md)
from an eleven. Thus the lists must be a singleton and a doubleton.

## The local Gram test

Work with the [state-weighted vectors](MODEL.md), their full context
projections and the real parts of Hermitian products. Denote the two
$B$-neighbours of $q$ by $b_1,b_2$. Give each event of $A$ or $T$
a mask from 0 to 3 according to its contacts with these two columns,
giving $b_i$ bit $2^{i-1}$. The masks of $x,q$ are 0 and 3.

We can connect $x$ to every column outside this pair and $q$ to
every mask-zero event in $A$. The new edges preserve triangle freedom
because the opposite lists of $x,q$ remain respectively $\{q\}$
and $\{b_1,b_2\}$. This adds only allowed contacts, imposing no
nonzero-overlap requirement.

Use $x$ individually, then one group per nonempty mask class in
$A-\{x\}$. Use $b_1,b_2$ individually and the remaining $B$ columns
together. Use $q$ individually, then all four mask classes of
$T-\{q\}$, allowing empty groups. Cross contacts follow the specified
masks, the lists of $x,q$ and the two additions just made. Groups in
$A,T$ whose masks intersect are nonadjacent by triangle freedom.
Unspecified cross contacts are left free.

Write $a_i$ for the count in all of $A$ with mask $i$.
The 115 tests use precisely
$$
\sum_{i=0}^3a_i=10,\qquad a_0\ge1,\qquad
0\le a_1\le a_2,\qquad a_3\ge0,\qquad a_1+a_3\ge1.
$$
Here we may exchange the columns, and each has a neighbour in $A$
by positivity. No counts on $B,T$ are required.

For each group $i$ take $F_i$ equal to the sum of its weighted vectors.
Include in the Gram the state, all $F_i$ and, for $i$ in $A$, both
$P_B F_i,P_T F_i$. The order is at most 24.

* The state product of a group and of each of its projections equals
  $p_i=\|F_i\|^2$. The group sums in each context equal the state.
  When the group size $s_i$ is specified, $9p_i\le s_i$.
  Distinct groups of one context are orthogonal, as are groups
  joined by no contacts.
* A projection can be added to one argument if the other is in its
  range. Across a complete pair of groups, their projections onto
  the third side are orthogonal by triangle freedom. The opposite
  projections of a singleton are orthogonal for the same reason.
* Since $P_T f_x$ lies on the line of $q$, it is orthogonal to
  $F_i$ for every nonzero mask group in $A$. For a mask-zero
  group of $A$ it is orthogonal to $P_B F_i$, since that projection
  avoids both columns seen by $q$.
* For every union of $s$ events formed from whole groups of $A$ with
  sum $F$, impose
  $8(P_B F,P_T F)\le(s-1)\|F\|^2$. Indeed,
  $(2P_B+2P_T-I)$ preserves the norm of each individual event
  by triangle freedom, so the inequality follows by Cauchy on
  their sum.

Finally impose $40p_x\ge1$. In each test
[the integer certificate](mixed_high_leaf.json.gz) combines
equalities, nonnegative terms and a factored Gram multiplier.
The constant plus the sum of absolute nonconstant coefficients
is strictly negative. Every variable is a Gram entry of vectors of
norm at most one, so this is impossible.

Run **python3 -B -S mixed_high_leaf.py** to
[check](mixed_high_leaf.py) the 115 contradictions with only the
standard library. Optional regeneration uses
**python3 -B mixed_high_leaf.py --generate**.
