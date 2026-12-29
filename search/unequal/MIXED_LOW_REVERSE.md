# Reverse degrees at a two-neighbor event

**Theorem.** Suppose $A,B$ are two tens and $x\in A$ sees just
$y,z\in B$ in a triangle-free extension. Then
$$
d_A(y)+d_A(z)\le12.
$$
Among all twenty events in both directions together, **at most
one** two-neighbor event can reach equality. These claims hold
for any third size, real or complex vectors, arbitrary positive
probabilities and all dimensions.

## Local inequalities

Put $\delta_i=1-9p_i$ and $D=\delta_x+\delta_y+\delta_z$.
Let $r=d_A(y)$, $t=d_A(z)$. If $|A|=10$, the following bounds
apply even with both other context sizes unrestricted.

| $r$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $1000D$ strictly above | 1150 | 510 | 380 | 378 | 443 | 602 | 868 | 1243 | 1616 |

The same holds for $t$ by exchange. Ten is impossible because
each neighbor of $y$ in the third context $C$ must see some member of
$A$ missed by $y$.

The next table assumes **maximality**, with all three context sizes
unrestricted. Write $m=d_C(x)$ and $h=|C|-m$.

| Condition | $1000D$ strictly above | $1000p_x$ strictly below |
| --- | ---: | ---: |
| $m=1$ | 1110 | |
| $m=2$ | 590 | 81 |
| $m=3$ | 398 | 93 |
| $h=4$ | 574 | 86 |
| $h=5$ | 403 | 94 |

For $h\le3$ use [the stronger two-step bound](MIXED_LOW.md)
$1000D>1088$ even without maximality.

All rows use the [grouped projection test](MIXED_LOW.md#projection-test-and-verification)
with $x$ and its two neighbors marked individually. Split $A-\{x\}$
and $C$ into the groups with adjacency masks $0,1,2,3$ on $y,z$
in that order. The only required counts in the reverse test are
as follows. Groups $0,2$ of $A$ together have size $10-r$, and
groups $1,3$ together have size $r-1$. Use the group bounds also
for each union with $x$ adjoined. As in the previous test one may
complete $x$ to all of the mask-zero group in $C$. In a maximal
extension this group has size $m$ and the other three together
have size $h$. In the second table use only the indicated one
of these counts.

## The high reverse sums

Now suppose $B$ is a ten as well. Each reverse degree is at most
eight by [the two-miss bound](NO_CONSECUTIVE.md) and their sum
at most fourteen by [the excess bound](MIXED_HIGH_TENS.md).
Suppose the sum reaches twelve and take $r\le t$. At most five
members of $A$ see both $y,z$ by [the common-list theorem](COMMON.md).
With $k$ such members besides $x$, the exact mask counts outside
$x$ in $A$ are
$$
(11-r-t+k,\ r-1-k,\ t-1-k,\ k),
\qquad r+t-11\le k\le\min(4,r-1).
$$
Use these counts and the group size eight in $B-\{y,z\}$.
All sums above twelve give contradictions. For sum twelve,
the tests instead give $1000D>1045$.

## A shared endpoint

Return to $|A|=10$ with both other sizes arbitrary. Suppose another
$x'\in A$ sees exactly $y,w$ in $B$. Here $w\ne z$ by
[strict expansion](SHIFTED_HALL.md). Then
$$
r\le6,\qquad
r=6\ \Longrightarrow\ t\le4,\qquad
r=5\ \Longrightarrow\ t\le6 .
$$
The last two restrictions apply to $d_A(w)$ too.

To check this, keep $x,x',y,z,w$ as singletons with both short
lists fixed. Use just one group for $C$ and one for the unmarked
members of $B$, both without cardinality bounds.

* For $7\le r\le9$ split the other eight members of $A$ by adjacency
  to $y$, giving groups of sizes $r-2,10-r$.
* For $r=6,\ 5\le t\le9$ or $r=5,\ 7\le t\le9$ split the eight by
  adjacency to $y,z$. With $k$ common neighbors of $y,z$ including
  $x$, their counts in mask order are
  $(10-r-t+k,r-1-k,t-k,k-1)$.
  Test every $r+t-10\le k\le\min(r-1,t)$.

All these tests give contradictions. Contacts from unmarked rows
to $w$ remain unspecified throughout.

## Uniqueness and implementation

Two events attaining reverse sum twelve would have to share an
event in their two triples since $2(1.045)>2$, the total deficit
in both tens. In opposite directions this is impossible because
both endpoints of either list have reverse degrees at least four.
In the same direction the shared endpoint has degree at most six.
At degree five or six the other endpoint cannot reach the necessary
seven or six by the preceding result. At degree four both private
endpoints would have degree eight. Their probabilities sum to less
than $2(38/1000)<1/9$ by [the degree-eight bound](MIXED_HIGH_TENS.md),
impossible since the other eight probabilities total at most $8/9$.

Run **python3 -B -S mixed_low_reverse.py** to verify the
[63 certificates](mixed_low_reverse.json.gz) by the same
integer test as [before](MIXED_LOW.md). For an entry $b$ in
a cost table the contrary inequality is
$9000(p_x+p_y+p_z)\ge3000-b$. Run
**python3 -B mixed_low_reverse.py --generate** for optional regeneration.

The [optional model rows](mixed_low_reverse.py) in
`apply(s, maximal=True)` use the directed edge profile $(x,y)$.
Its cell in $B$ seeing $x$ alone consists of the single event $z$,
so all three probabilities are available. For two tens, summing
$6-r$ over both neighbors gives $12-r-t\ge0$. Summing
$2r-11$ over both gives $2(r+t-11)$, whose total over both tens
is at most two. The model averages the two orders, giving an upper
bound of one after multiplying the directed pair frequencies by
$|A||B|$. It also uses the [single singleton](MIXED_LOW_OPPOSED.md)
and [single third-side event missing three](MIXED_LOW.md) counts.
Set `maximal=False` to omit the maximality-dependent rows.
