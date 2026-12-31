# Two sixes into the eleven cannot share two neighbors in the opposite ten

[Integer replay](six_overlap.py) · [71 certificates](six_overlap.json.gz) · [Reconstruction](audit_six_overlap.py)

**Theorem.** In any positive $(10,10,11)$ realization over either
field in arbitrary dimension, take a maximal triangle-free extension
with all directed degrees at least three. Write $A,T$ for the tens
and $B$ for the eleven. If $x_0,x_1\in A$ each see six members of
$B$, their triples in $T$ intersect in **at most one** event.

Thus for each pair in $T$ the number of common $A$ neighbors
seeing six in $B$ is at most one. This improves the
[capacity for union size four](SIX_PROFILES.md#two-common-neighbors-of-sixes-toward-the-eleven)
from two to one. In particular if a six from $A$ to $T$ is also
present, [both triples are inside that six](SIX_TWO_COMPANIONS.md)
and must meet in **exactly one** position. The theorem does not
exclude a pair meeting in one position, nor two disjoint triples
in the absence of the six between tens.

## The four positions

By [the role decomposition](SIX_ROLES.md) the two lists in $T$
are triples. Equal lists on either side would allow merging two
rows, contradicting [the exclusion at thirty](../audit30/README.md)
or the nine-event bound. Suppose the triples are
$\{y_0,y_1,t_i\}$ for $i=0,1$. Let $U_i$ be the five positions in
$B$ missed by $x_i$. They are the union of the three lists in $B$
of the triple, by maximality.

The distinct lists of $y_0,y_1$ have size at least three each and
lie in $U_0\cap U_1$. Thus this intersection has size exactly four.
By [incomparability](SIX_INCOMPARABLE.md) each list is a triple.
Label the four positions $0,1,2,3$ with $y_j$ missing just $j$ in
this set. Write $U_i=\{0,1,2,3,a_i\}$. Then $t_i$ sees $a_i$
and misses a set $M_i$ among the four positions. Its list has
size three or four. A singleton omission of 0 or 1 would give
comparable lists. Thus $M_i$ is any pair or a singleton 2 or 3.

Independently exchange the roots with their private labels, the
two shared neighbors with positions 0 and 1, and positions 2 and 3.
This leaves 15 unordered patterns. In the table a string lists the
positions omitted, so 02 stands for the set containing 0 and 2.

| $M_0$ | $M_1$ | Possible count tuples | Certificates |
| --- | --- | ---: | ---: |
| 01 | 01, 02, 2, 23 | 5, 7, 4, 5 | 1 each |
| 02 | 02, 03, 12, 13 | 10, 10, 7, 7 | 1, 10, 7, 7 |
| 02 | 2, 23, 3 | 6, 10, 6 | 1, 16, 6 |
| 2 | 2, 23, 3 | 4, 4, 4 | 1, 4, 4 |
| 23 | 23 | 7 | 10 |
| **Total** | | **96** | **71** |

## Projecting the distribution of each triple

Mark the roots individually and keep the other eight events of
$A$ together initially. In $T$ separate the four displayed events
and group the remaining six. In $B$ separate the four positions
and $a_0,a_1$, grouping the remaining five. Prescribe both lists
of each root and the $B$-lists of the four marked members of $T$.
Seven patterns already give contradictions at this step.

For the other eight, partition $A$ by adjacency to $y_0,y_1$.
Record counts $(n,r,s,e)$ for both, only the first, only the
second and neither. The two roots count towards $n$ but retain
individual labels. Call the last class $E$. Use the
[98 distributions](SIX_TRIPLES.md) separately at each root.
In its five positions the omissions of $y_0,y_1$ must be
$\{0,a_i\},\{1,a_i\}$. The other root sees precisely $a_i$ there
and has role exactly $\{y_0,y_1\}$. Require that this role occur
and allow this singleton. Reading the third omission and summing
the role counts over membership in the first two gives all allowed
tuples for $M_i$. Intersect the two sets of tuples and quotient
by any remaining exchange of the shared neighbors. This gives
55 tuples for the eight patterns still under consideration.

A row seeing both shared neighbors misses all four positions.
A row seeing only $y_j$ sees just position $j$ among the four.
Indeed it must meet the list of the other shared neighbor by
maximality. Prescribe these contacts and the two shared columns
on $A$. All but four tuples now give strict contradictions.

## The four refinements

The remaining tuples are $(2,1,2,5)$ and $(2,2,2,4)$ for each
of $(02,23)$ and $(23,23)$. Now $t_1$ sees $0,1,a_1$. Besides
$x_1$ it can see only a subset $K$ of $E$. With $k=|K|$ we have
$$
 2\le k\le e-\max(3-r,3-s)=3.
$$
Indeed, the lower bound is the degree requirement and positions
0 and 1 must each see at least three in $A$, avoiding $K$.
Split off $K$, prescribe the full $A$-list of $t_1$, and forbid
contacts of $K$ to its three neighbors in $B$. Force all available
contacts at 0 or 1 when just three remain. Forbid contacts of a
private class to $t_0$ when its required position is seen by $t_0$.

All four tests with $k=3$ give contradictions, as does $(23,23)$
with $k=2$ and $r=1$. The last three cases are as follows.

* **$(23,23)$ and $r=2$.** By root exchange both $t_i$ must see
  two members of $E$ besides their respective roots. Write $h$ for
  the intersection size of these pairs. If $h=0$ then neither
  position 0 nor 1 could see three in $A$. For $h=1,2$ group $E$
  by the two memberships. Specify both lists into $A$, forbidding
  contacts to the corresponding $B$-neighbors and imposing the
  same minimum degree test at 0 and 1. Both tests give contradictions.
* **$(02,23)$ and either $r$.** Split the $r$ rows seeing only
  $y_0$ by whether they see $t_0$. Let $d$ count those that do.
  These rows see just 0 of the four positions. Since $t_0$ sees
  $1,3,a_0$, each of the $r$ rows sees exactly one of $t_0,a_0$
  by maximality and triangle freedom. Impose these contacts.
  This resolves all $0\le d\le r$ except $(r,d)=(1,0)$.
* **$(r,d)=(1,0)$.** The missing pair $t_0,0$ needs a witness
  in $D=E\setminus K$ of size three. The roots miss 0, the
  single private row there misses $t_0$ and $K$ misses 0.
  At least one member of $D$ sees 1, hence misses $t_0$.
  Split $D$ by contact to $t_0$, which occurs once or twice.
  Those seeing $t_0$ miss $1,3,a_0$. A unique witness must
  see 0, and a unique remaining member must see 1. These last
  two tests both give strict contradictions.

## Conditions and replay

Use the [grouped projection conditions](SEVEN_SHADOW.md#verification)
with all other cross contacts free. Average only over permutations
preserving the specified contacts and group sizes. Include
$$
 3/25\le p_{x_0}+p_{x_1}\le37/200
$$
by the [eight-row bound](EIGHT_ROW_STRICT.md) on the other eight
and [one exchange in both lists](ONE_STEP.md). Include the same
upper bound on $y_0,y_1$ when $r=s=1$, and on $t_0,t_1$ in the
$h=2$ test, again by one exchange on each side.

Run these from this directory with assertions enabled.

~~~sh
python3 -B -S six_overlap.py
python3 -B -S audit_six_overlap.py
~~~

The second program starts from the same 98 distributions and
relabels all five positions independently. It reconstructs contacts
on 31 individual events, checks the group relations, scalar rows
and projected products, and compares two integer expansions with
the absolute residual allowance at coordinate bound ten.
It checked 1,252,925 ordered column pairs. The largest of the 71
integer upper bounds including residuals was $-55871326990779780$.
Optional numerical generation uses `python3 -B six_overlap.py --generate`.
It is separate from checking the published integers.

## If four sixes from one ten use the fewest possible neighbors

Suppose four members of $A$ see six in $B$. Their four triples use
at least six members of $T$, since the sum of their sizes is 12
and the sum of pairwise intersections is at most six. Equality
requires every pair to meet once and no position to be in three
triples. Thus the six members of $T$ are indexed by the edges of a
complete graph on the four roots, each root using its three incident
edges.

**In this equality case the four roots have exactly four common
neighbors in the eleven. Of the six members of $T$, at most one
sees four members of the eleven and all others see three.**

Let $U$ be the union of the four five-sets $U_i$ missed by the
roots in $B$. This is precisely the set reached by the six edge
positions, so $|U|\ge7$ by [strict expansion](SHIFTED_HALL.md).
For $b\in U$ let $m_b$ count the five-sets containing $b$.
Each such $b$ sees some edge position, so $2\le m_b\le4$.
Every edge position seeing $b$ has both ends among these $m_b$
roots. Therefore the number of contacts from the six positions
to $U$ is at most
$$
 \sum_{b\in U}\min\left(5,\binom{m_b}{2}\right)
 =\sum_{b\in U}(2m_b-3)=40-3|U|,
$$
where five uses the [exclusion of a six from the eleven](SIX_ORIGIN.md).
The minimum degree gives at least 18 contacts, so $|U|=7$ and
there are at most 19 contacts. This proves both assertions.
The four common neighbors each see at least three of the other
four members of $T$ and none of the six edge positions. It remains
open whether even this equality case is possible.
