# A ten has at most five low events across both directions

**Theorem.** In a positive three-context GHZ realization, at most
**five events** of a ten can have at most two neighbors in either
of the other contexts. This counts events, so an event low toward
both sides counts once. The result holds in every triangle-free
extension, over either field and in every dimension, for arbitrary
sizes and probabilities of the two remaining contexts.

The [separate bound](FIVEANY.md) of four toward each fixed context
still applies. In particular five low events, if possible, require
both directions. The argument below does not need that separate bound.

## Six marked events would have incomparable lists

Call the ten $C$ and the other contexts $A,B$. Suppose six events
of $C$ are low. Assign each of the six to one side toward which it
is low. Write $t_i=9p_i$ and $\delta_i=1-t_i$. All scaled masses
belong to $[0,1]$, and the deficits in $C$ sum to one. Each low
event satisfies
$$
t_i\le Q=9\cdot2209/23425<45/53
$$
by the [simplex inequality](SIMPLEX.md) or the
[singleton bound](../../exclusions/20-single-neighbour.md).
No singleton is possible, since $16/25+5(8/53)>1$.

For **any** two events of $C$, at least four of the six are
outside the pair. Their pair deficit therefore satisfies
$$
\delta_i+\delta_j<1-4(8/53)=21/53<2/5 .
$$
By [the chain bound](CHAIN.md), no two lists on a common side are
nested, even allowing equality. Thus each assigned list is a
two-element set and every other event of $C$ sees at most one
of its two elements.

Let $W$ be the four remaining events in $C$. Several small tests
below mark $w,v$ of largest and second-largest $t$ in $W$, breaking
ties arbitrarily. Write $T=\sum_{i\in W}t_i$, so
$$
T\le t_w+3t_v\le4t_w .
$$
Choose either side under consideration as the column context. Only
the marked columns are used. A mask records a row's contacts with
these columns, assigning bit $2^j$ to column $j$ starting at zero.
It gives no information about any other contacts.

## Assigned lists on a common side are disjoint

Otherwise take two overlapping lists $01,12$ in column notation,
with masks $3,6$. Write $X$ for their combined scaled row mass.
The [two-edge path bound](ROWCAPS.md) gives $X<9(1793/10000)$.
The four other assigned rows give
$$
X+T\ge9-4Q>5.605 .
$$

Up to exchanging the two endpoints, $w$ has mask $0,1,2$ or $5$
because it cannot see a whole assigned pair. For masks $1,2$ the
Gram test below gives $X+4t_w<5.605$. For $0,5$ the reversal is
still available, so $v$ also has mask $0,1,2$ or $5$ up to reversal.
All eight tests give $X+t_w+3t_v<5.605$. This excludes the overlap.

## Four assignments to one side are impossible

Select any four such assignments. Label their four disjoint pairs
$01,23,45,67$. Their combined scaled mass $X$ satisfies
$$
X+T\ge9-2Q>7.302 .
$$
Permute the pairs and exchange their endpoints freely. If $w$ hits
zero, one, two or four pairs, its mask becomes $0,1,5,85$
respectively. All four tests give $X+4t_w<7.302$.

Otherwise $w$ hits three pairs, with mask $21$. On each of those
three pairs $v$ hits neither endpoint, the same endpoint, or the other
endpoint. Sort these choices, retaining ten possibilities. On the
last pair $v$ hits neither endpoint or the first after exchange.
The resulting twenty tests all give $X+t_w+3t_v<7.302$.

## Three assignments to each side

Choose the side with larger assigned mass $X$, breaking ties
arbitrarily. Now $2X+T\ge9$. Use its three disjoint pairs as columns.
For any two distinct $i,j\in W$ put
$$
E_{ij}=2(X+t_i+t_j) .
$$
The mean of these six quantities is exactly $2X+T$.

Call a pair of rows in $W$ exceptional if one of the following holds.

* One row hits two assigned pairs and the other hits only the third.
* Both rows hit two assigned pairs, missing different pairs. On the
  one assigned pair both hit, they hit opposite endpoints.

The Gram tests give the following bounds, with decimals exact.

| Contacts of $i,j$ | Strict upper bound on $E_{ij}$ |
| --- | ---: |
| Exceptional | 9.003 |
| Same mask hitting two pairs | 8.920 |
| All other cases | 8.989 |

For coverage, record a row's contacts on each pair as $0,1,2$
for neither, first or second endpoint. After exchanging endpoints,
the two rows' choices are $(0,0),(1,0),(0,1),(1,1),(1,2)$.
Sort the three choices by permuting assigned pairs. Exchange the
two rows to make $(1,0)$ at least as frequent as $(0,1)$. This
leaves 24 tests. The exceptional masks are represented by $(5,16)$
and $(17,36)$, and the second line by $(20,20)$.

At least five of the six pairs in $W$ must be exceptional since
$4(9.003)+2(8.989)<54$. In particular every vertex of this
four-vertex graph lies in a triangle of exceptional pairs. Such a
triangle must consist entirely of rows hitting two assigned pairs.
Indeed the two neighbors of a row hitting just one pair would both
hit exactly its complement and could not be exceptional together.

There are only three possible omitted pairs for four rows. Two rows
omit the same pair and are therefore nonexceptional together.
All five other pairs of rows must be exceptional. The remaining two
rows omit the other two assigned pairs in some order. On each pair
hit by the two rows with repeated omission, one of these remaining
rows also hits that pair. Both repeated rows must hit the endpoint
opposite to it, so they have **identical masks**. This gives
$5(9.003)+8.920<54$, the final contradiction.

## Gram test and verification

Use [the forest construction](FIVEANY.md) with $m$ displayed rows
and the columns in the assigned pairs. The
[generator of the Gram entries](../degree30/verify_degree_two_star.py)
uses [the following identities](../degree30/verify_forest.py).
Let $f_i$ be the state-weighted vectors, $P_i$ their projections to
the third context and $T_i$ their projections to the opposite side
between rows and columns. Take the real Gram matrix of the state
and all three vectors per displayed vertex.

* All three products against the state equal $p_i=\|f_i\|^2$.
  Distinct events of a context are orthogonal. Across contexts a
  noncontact kills $(f_i,f_j)$ and a contact kills $(P_i,P_j)$.
* Projection gives $(f_i,P_j)=(P_i,P_j)$. Across sides
  $(f_i,T_j)=(f_i,f_j)$, while within a side
  $(f_i,T_j)=(T_i,T_j)$. The opposite projections $P_i,T_i$
  are orthogonal by triangle freedom. Disjoint displayed supports
  give orthogonal $T$ vectors for two rows if at least one of the
  rows has a complete list displayed. Two additional rows may
  share an unlisted column.
* Sum the products of each assigned row with its two displayed
  columns to $p_i$. Impose the mass caps above and $9p_i\le1$
  for all displayed vertices. Use $t_w\ge t_v$ when these two
  are ordered. Impose the weak negation of the claimed score bound.
* For the sum $R$ of undisplayed row vectors, apply Cauchy to the
  sum of the $10-m$ vectors $2(P_i+T_i)-f_i$, each of squared
  norm $p_i$. If $P,T$ denote the corresponding projections then
  $8(PR,TR)\le(9-m)\|R\|^2$. Expanding gives
  $$
  (m-1)-(m+7)\sum_{i=1}^m p_i+
  8\sum_{1\le i\ne j\le m}(P_i,T_j)\le0 .
  $$

Run **python3 -B -S five_combined.py** for the [integer
check](five_combined.py) of the [58 certificates](five_combined.json.gz).
Each integer combination of equalities, nonnegative terms and a
factored PSD multiplier has constant plus sum of absolute residual
coefficients strictly negative. Every variable is a Gram entry of
modulus at most one, so this gives an exact contradiction. The
largest matrix has order 43. Optional regeneration uses
**python3 -B five_combined.py --generate**.

For a second check, run `python3 -B -S audit_combined.py`. The
[audit](audit_combined.py) matches the mask orbits using the two
hit counts, number of pairs hit in common and number of shared
endpoints for the disjoint patterns. It constructs every equation,
inequality and all 75,718 matrix entries again and compares them
before a second integer expansion. The largest upper bound is
$-99653222578904089276$.
