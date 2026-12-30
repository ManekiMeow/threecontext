# A six towards either ten has exactly three other neighbors

Take a positive $(10,10,11)$ three-context GHZ realization over either
field in any dimension, and a maximal triangle-free extension with all
directed degrees at least three. **An event with six neighbors in a ten
has exactly three in the remaining context.** The case where the event
itself belongs to the eleven follows immediately from
[strict expansion](SHIFTED_HALL.md) applied to its neighbors in the
other ten. The new case is a six between the tens.

Let $x\in A$ see six in $B$, with $|A|=|B|=10$, and write $T$ for
the eleven, $Y=N_T(x)$, $W=N_B(x)$ and $U=B\setminus W$.
By triangle freedom the $B$-lists of $Y$ fit inside the four positions
of $U$. Five members of the eleven would require at least five
positions by [strict expansion](SHIFTED_HALL.md). Assume $|Y|=4$.

## Eleven partitions

Lists into one context are distinct among the events of any other
context. Otherwise summing two events with the same list and taking
the union of the remaining lists preserves triangle freedom. This
contradicts the [thirty-event exclusion](../audit30/README.md).
Thus each member of $Y$ sees all four or misses a different single
position. Label the four columns $b_1,\ldots,b_4$ and the four rows
$y_1,\ldots,y_4$. There are $m=3$ or $4$ triple lists
$N_B(y_i)=U\setminus\{b_i\}$, $i\le m$. If $m=3$ then
$N_B(y_4)=U$.

Maximality makes $a\in A$ adjacent to $y_i$ exactly when
$N_B(a)\cap U$ is disjoint from $N_B(y_i)$. Partition $A$ as follows.

* $S$ misses all of $U$, so sees all of $Y$. It contains $x$.
* $D_i$ meets $U$ just in $b_i$, for $i\le m$. It sees only $y_i$
  in $Y$. Each such $D_i$ is nonempty since a common neighbor must
  witness the missing pair $y_i,b_i$.
* $E$ is the remainder and sees none of $Y$.

Write $s=|S|$, $t_i=|D_i|$, $g=|E|=10-s-\sum t_i$ and order the
$t_i$ nondecreasingly. For $m=3$ put $t_4=0$ in the following
inequalities. For every $i\le4$, the $A$-degrees of $y_i$ and $b_i$
give
$$
s+t_i\ge3,\qquad g+t_i\ge3 .
$$
Equality in the second forces all members of $E$ to see $b_i$.
These restrictions give the following table, omitting $t_4=0$.

| $m$ | $s$ | $t_1\cdots t_m$ |
| --- | --- | --- |
| 3 | 3 | 111, 112 |
| 3 | 4 | 111 |
| 4 | 1 | 2222 |
| 4 | 2 | 1111, 1112, 1113, 1122 |
| 4 | 3 | 1111, 1112 |
| 4 | 4 | 1111 |

## Two refinements

Use the [grouped projection inequalities](SEVEN_SHADOW.md#verification)
with the eight marked rows and columns as singletons. Group $W$ and
$T\setminus Y$ separately, and split off $x$ from $S$. Use the above
contacts on $Y,U$ and all contacts of $x$. Nine of the eleven entries in
the partition list give integer contradictions at this stage.

* For $s=1$, $t=2222$, the sole member of $E$ sees every position of
  $U$. Split its $k$ neighbors off from $T\setminus Y$. They all
  miss $U$. Use $k=3,4,5,6$ by the [degree-seven exclusion](SEVEN_SHADOW.md).
* For $s=2$, $t=1122$, the sole member of $S\setminus\{x\}$ sees
  all of $Y$. It must see at least one further member of $T$, since
  identical lists in $A$ are impossible. It sees at most two further
  members by the same upper bound. Split off these $k=1$ or $2$
  neighbors from $T\setminus Y$.

All six refinements give integer contradictions. In both tests the
remaining group in $T\setminus Y$ misses the row used for the split.
No size or contact from the other refinement is imposed. All groups
are of size at most seven.

## Verification

Run `python3 -B -S six_across.py` from this directory. The
[checker](six_across.py) verifies the [15 certificates](six_across.json.gz)
using residual coordinate bound ten. Optional regeneration uses
`python3 -B six_across.py --generate`. The simultaneous permutations
among equal $t_i$ apply only to the displayed groups. No symmetry of
the realization is assumed.

The [additional check](audit_across.py) reconstructs the partitions
and contacts. It checks all 209,422 ordered pairs of allowed columns,
all scalar equations and inequalities, all trace blocks and the
restriction to sums and differences. It compares two arithmetic
expansions coefficient by coefficient. The largest of the fifteen
integer upper bounds is $-1327872121925703275$.
Run `python3 -B -S audit_across.py`.
