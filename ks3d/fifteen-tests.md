# Fifteen compulsory tests of the product equations

Let five real bases survive at $x$. Suppose no projection class
modulo a quarter-turn contains four or more occurrences. This is
the case covered by [§20](five-angles.md). Use an inclusion-minimal
family of required bases and keep every edge.

Number the fifteen survivor rays in circular order modulo 15, as in §20.
An occurrence pair is **linked** if it passes the chain test of
[§23](survivor-components.md) for some generic quadrant. This includes
a direct perpendicularity between different bases. Count each pair of
occurrences just once regardless of its two bases or its possible chains.

**Theorem 31.1.** Mark a position $v$ when the other two members of
its basis have at least four positions strictly between them on the
arc avoiding $v$. Let $s$ be the number marked. There are at least

$$
\max(4,\lceil s/2\rceil)
$$

links between positions at circular index distance **five, six or seven**.
Every marked position must occur among their endpoints. Through order
30, writing $r=m_x$ and $r_3$ for the number of triple classes, there
must be at least

$$
\max\left(0,\ s-r-r_3-
\left\lfloor\frac{28-4r+2r_3}{3}\right\rfloor\right)
$$

**additional direct perpendicularities** between different bases at
index distance four. Both bounds are on occurrence pairs, whereas
[§30](five-connected.md) requires connectivity between bases.

## Four choices and their opposite

Every four successive positions fit in a generic open quadrant. By
§20 their span is at most a right angle, and equality is impossible
since two consecutive perpendicular directions in one class are
four index steps apart. No fifth position fits. The four positions
therefore hit four different bases.

The remaining basis has exactly one member $v$ in the opposite quadrant.
Impose these five choices. By [§21](quadrant-implications.md) some
member of the four must link to $v$ **at that very orientation**, since
the other four have the same sign. This supplies fifteen tests. For
each window one may use the entire open interval of orientations
containing it. Different links may be required in different parts
of this interval.

In one basis let the three distances in cyclic order be $m_1,m_2,m_3$.
Each is at least four and they sum to fifteen. For a gap of $m$ steps,
exactly $m-4$ of the four-position windows lie strictly in that gap.
Their opposite choice is the third member $v$ of this basis. Indeed
the other two are just outside the gap and neither can be opposite
a quadrant contained between them, since the gap has angular length
strictly below $\pi$. More explicitly, the quadrant begins after
one boundary member and ends before the other. Both boundary members
are less than a right angle away from the nearer end of the quadrant.
The possible counts for the three members are therefore

| cyclic distances up to permutation | tests as the opposite choice | marked positions |
|---|---|---:|
| $4,4,7$ | $0,0,3$ | 1 |
| $4,5,6$ | $0,1,2$ | 2 |
| $5,5,5$ | $1,1,1$ | 3 |

The $m-4$ windows are consecutive shifts by one. Any one link to $v$
used for all these tests must end in their intersection. In particular
for three tests the intersection consists of positions $v+7,v+8$.
Every position in any of these windows lies at distance at least five
from $v$, since both boundary members are at least four steps from $v$.
This proves the bound $\lceil s/2\rceil$.

## Why at least four links are needed

Only $s=5,6$ need attention. Read the fifteen positions in the cyclic
order obtained by adding four. Bases of the first row of the table
are three consecutive positions in this order, with the marked member
in the middle. A second-row basis has cyclic distances $1,5,9$ in
this order since $4^{-1}=4$ modulo 15.

If $s=6$, there are four consecutive triples and a second-row basis.
Every distance between consecutive members of the latter must be
one modulo three, since the intervening positions are tiled by whole
triples. This rules out $5,9$.

If $s=5$, all five bases are consecutive triples. A marked member
using just one link for its three tests needs an endpoint at
$v+7$ or $v+8$, two steps away in the new order. This endpoint is
unmarked. If $l$ marked members use just one link, count at least
$l+2(5-l)$ incidences at marked members and $l$ more at unmarked
members. This requires **five** links.

## Extra contacts at distance four

The circular order by steps of four has $15-r-r_3$ positive angular
spacings by [§19](minimal-family.md) and §20. Exactly $15-s$ of these
are internal to one basis, by the table. This leaves $s-r-r_3$ between
different bases. Each is either a direct perpendicularity or is
charged in Proposition 20.3. For the number $D$ charged, that bound
gives

$$
3D\le28-4r+2r_3
$$

through order 30. Subtraction gives the claim. A direct edge here
is a link since the projected directions are obtuse and can be
eligible with opposite signs on a nonempty open interval. None of
these edges pays for the preceding fifteen tests.

### Example of the combined restriction

Suppose the circular order consists of a word of five different
bases repeated three times. Then $s=15$, giving eight links of
distance at least five. At distance four only five different basis
pairs are possible, each with at most one direct edge since these
bases are disjoint. Thus $D\ge10-r-r_3$, and

$$
5r_3\ge r+2 .
$$

In particular some class must be triple. With just one required basis
through $x$, all five possible direct edges must occur in addition to
the eight longer links. There are only ten basis pairs, so at least
three of these thirteen occurrence pairs need a chain with an internal
pair at a pole.
