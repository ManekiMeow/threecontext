# A probability bound from two steps through a ten

**Theorem.** Take any event $x$ outside a ten-event context $T$ in
a positive three-context GHZ realization. Write $Y=N_T(x)$, $k=|Y|$,
$M=\sum_{y\in Y}p_y$. Let $B$ be the remaining context and set
$Z=\bigcup_{y\in Y}N_B(y)$, $m=|Z|$. Then

$$
\boxed{18p_x+6M < \max(1,m-1).}
\tag{1}
$$

The result holds for arbitrary sizes of the two other contexts,
arbitrary probabilities and dimension, over either field and in
every triangle-free extension. Since $Z$ is disjoint from $N_B(x)$,
one can replace $m$ in (1) by $|B|-d_B(x)$.

The following strict upper bounds on $p_x$ also hold. Except at
$m=1$, each row improves the sector bound using the number of
missed columns alone. The older [two-singleton estimate](../../exclusions/20-single-neighbour.md)
already gives $p_x\le 1/121$ at $m=1$.

| $m$ | Bound | Additional condition | Stronger bound |
| ---: | ---: | --- | ---: |
| 1 | $1/120$ | | |
| 2 | $59/2000$ | | |
| 3 | $1/16$ | $k=1$ | $191/5000$ |
| 3 | $1/16$ | $k=2$ and some $y$ sees all three columns | $13/250$ |
| 4 | $11/125$ | | |
| 5 | $132/1250$ | $k=4$ | $1013/10000$ |

For $m=3,k=2$ the stronger bound also holds when one of the two
lists is a singleton. Indeed [Theorem 3.93w](../../exclusions/45-leaf-edge.md)
forces the other list to have at least three members.

## Any two rows of one ten miss at least seven columns in total

Let the source $A$ also have ten events. For any two different
$x,x'\in A$,

$$
d_B(x)+d_B(x')\le 2|B|-7 .
$$

In particular, from a ten into the eleven at 31 events the sum of
two degrees is at most 15. There is at most one degree of eight
or more. A nine leaves all others at most six.

To prove this, use a maximal triangle-free extension. This can only
increase both degrees. Then $Z=B\setminus N_B(x)$ by maximality.
Let $m,m'$ denote the two numbers missed and $k,k'$ the two
degrees towards $T$. Each of $m,m'$ is at least two by
[the consecutive-singleton theorem](NO_CONSECUTIVE.md).
For $m\le6$ we have $k\le\max(1,m-1)$ by
[strict expansion](SHIFTED_HALL.md), since any $2$ through $8$
events of a ten see at least one more column than their number.
Larger sets contain an eight. Suppose $m\le m'$ and $m+m'\le6$.
If either $T$-list is a singleton, the other has size at least three
by [Theorem 3.93w](../../exclusions/45-leaf-edge.md).
The only possibilities for $(m,m';k,k')$ are $(2,4;1,3)$ and
$(3,3;2,2)$.

When the $T$-lists are disjoint they use four events. The cap $1/9$
on the remaining events in each ten gives
$p_x+p_{x'}\ge1/9$ and $M+M'\ge1/3$. Adding (1) gives the
contradiction $4\le18(p_x+p_{x'})+6(M+M')<4$.

Otherwise a common $T$-neighbour sees a nonempty subset of
$Z\cap Z'$. By [the common-list theorem](COMMON.md),
$|Z\cup Z'|\ge5$, so $|Z\cap Z'|\le1$.
In the first case this would force $Z\subseteq Z'$ despite
$|Z|=2$. In the second the common neighbour has a singleton list
and each private neighbour must see all three columns. Thus both
probabilities are below $13/250$, contradicting
$2\cdot13/250<1/9$.

## Consequences starting in the eleven

In $(10,10,11)$ there are at most two events of the eleven with
degree at least eight towards **either** ten, counting an event
just once. Their individual deficits $1-9p$ exceed $1469/2000$,
while the total is two. A degree of at least seven costs more
than $7/16$ by the same table, so at most four events can have
such a degree. If one has degree at least eight, at most three
can have degree at least seven.

A nine towards one ten also forces every other degree towards that
same ten to be at most seven. In a maximal extension a nine has a
single intermediate neighbour and that neighbour sees just one
column. A second degree of at least eight would need a single
intermediate neighbour with at most two columns. It must be a
different neighbour since identical lists allow merging the two
source events, contradicting [the 30-event exclusion](../audit30/README.md).
This contradicts Theorem 3.93w in the intermediate ten.

## Proof of (1) and the probability table

Use state-weighted vectors $f_i$ of squared norm and state product
$p_i$ with sum $\psi$ on each side. All Gram entries use real parts
after applying the full complex orthogonal projections. Write
$X=p_x$. The state components in the two neighbour spans of $x$
and their orthogonal complement have masses $M,L,1-M-L$. Their
products with $f_x$ are $X,X,-X$. Cauchy therefore gives

$$
\frac1X\ge \frac1M+\frac1L+\frac1{1-M-L}
\ge \frac1M+\frac4{1-M}.
$$

In particular $18X+6M\le 24M/(1+3M)<6$, proving (1) when
$m\ge7$. For $m\le6$, strict expansion in $T$ gives
$1\le k\le\max(1,m-1)$ as above. The remaining proof uses small
integer certificates. The only other input for the table is the
[leaf bound](../audit30/input/inputs.md) $X\le1/25$ at $k=1$,
which covers the row $m=4,k=1$.

### Grouped test

Group $A$ into $x$ and its remainder, $B$ into $Z$ and its
remainder, $T$ into $T\setminus Y$ and $Y$. Use the
[projected group Gram and trace inequalities](PAIR_FIVE.md)
with sizes $(1,*)$, $(m,*)$, $(10-k,k)$, where $*$ signifies that
the size is unused. The forbidden pairs are $x$ against $Z$ and
$T\setminus Y$, and $Y$ against $B\setminus Z$. All are orthogonal
by the graph hypotheses. The test only allows, without requiring,
contacts on other cross pairs.

For clarity, if $f$ sums a group of known size $n$ and $P,Q$ are
the two opposite full projections, then
$\|(2P+2Q-I)f\|^2\le n\|f\|^2$ by Cauchy applied to its singleton
terms. Each summand keeps its norm by triangle freedom. This also
applies to unions of known sizes. The matrix version uses the list
$f,(P_j f)_j$ with one projection per allowed opposite group. Its
Gram is bounded above by $\|f\|^2$ times the sum of corresponding
Grams for the individual normalized events in the group. Their
opposite projection columns are orthogonal. The scaled trace
variables are at most $n\le10$ since starred groups do not use
this matrix test.

### Individual tests on three and four columns

For (1) at $(m,k)=(3,2),(4,3)$, and for the table at these pairs
and $(4,2)$, distinguish $x$, the $k$ events in $Y$ and the $m$
events in $Z$. Their only local data are the $k$ full lists in
$Z$, each a nonempty binary mask, with union all $m$ columns.
Sorting the lists up to column permutation includes repeated
lists. The $(3,2)$ case has masks $1,6$ or $1,7$ or $3,5$ or
$3,7$ or $7,7$. No graph on the unmarked events is specified.

Take the Gram of $\psi$ and all $P_D f_i$ for the marked events
$i$ and context projections $P_D$, of order $1+3(1+k+m)$.
Use the following identities.

* An event is unchanged by its own projection. Each state product
  is $p_i$. Distinct events of a context and known noncontacts
  are orthogonal. Also $9p_i\le1$.
* For two columns in the same range, the corresponding common
  projection can be removed from one argument. On an edge the
  projections of its endpoints onto the third context are orthogonal.
  For each event its own two opposite projections are orthogonal.
* The state equation holds on the full displayed lists $x$ into $Y$
  and each $y\in Y$ into $Z$. Also
  $(P_T f_x,\sum_{z\in Z} f_z)=X$ since $P_T f_x$ is supported
  on $Y$ and so is orthogonal to all columns outside $Z$.
* If $v=\sum_{y\in Y} f_y$, the $10-k$ remaining events have
  mass $1-M\le(10-k)/9$. Apply the preceding group inequality
  to $\psi-v$ to get
  $(1-k)(1-M)+8M-8(P_A v,P_B v)\ge0$.

[The checker](mixed_high.py) imposes the negation of the claimed
strict bound in each case. Run `python -B -S mixed_high.py` to
verify [all 123 integer separators](mixed_high.json.gz). For each
test the resulting linear combination of nonnegative terms,
equations and factored PSD contributions has constant plus ten times
the sum of absolute nonconstant coefficients strictly negative.
This suffices since the trace variables are bounded as above and
all other coordinates are Gram entries of vectors of norm at most
one. Optional regeneration uses `python -B mixed_high.py --generate`.

The code also supplies the additional cap on $10p$, the same-context
pair filter and averaged versions of (1) and the high-degree counts.
The bounds still permit individual degrees of six or more.
