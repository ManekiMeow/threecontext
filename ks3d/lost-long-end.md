# A full mark cancels an endpoint of a long pair

**Theorem 69.1.** In [§68](five-charges.md) the case $t=4,z=3$
is impossible. Thus four triples require $z=1$ or $2$.

There are five full marks and one unmarked extra. Reserve the
pair containing the latter. All other marked extras are paired
with survivors or with other marked extras. We count their
contributions outside the long pairs set aside in §48 and the
direct distance-six contacts. Each such contribution forces
the loss of a particular endpoint in that long-pair allowance,
with at most one exception.

## The lost endpoint

By reflection take an incoming mark at slot $j$ of a triple
$j,j+1,j+2$. Suppose it contributes a remaining target. By
§68 the target is $j+6$ and the triple $j+4,j+5,j+6$ has
strictly positive opposite product. Put
$\phi=a_{j+2}+a_{j+3}$ and denote the lower marked height by $y$.
The projections at $j+2,j+6$ differ by $\phi$, while those
at $j,j+2$ are opposite. Thus
$$
 y H_{j+6}=\cos\phi,\qquad y\ge 1/H_{j+2}.
$$
The second inequality uses the fact that its mate is original
or lower. Consequently
$$
 H_{j+2}\ge H_{j+6}/\cos\phi>H_{j+6},
 \qquad H_{j+2}H_{j+4}>1 .
$$
So the long pair $j+2,j+4$ is counted in §48. It is not an
opposite pair since $\phi>0$. Yet to block **target $j+2$**
from direction $j+4$ requires height
$$
 w=\cos\phi/H_{j+2}<1/H_{j+6}.
$$
This is below the original at $j+4$. Its mate must be strictly
higher than the original at $j+6$, hence must be the unmarked
extra. This accounts for the exception.

Distinct contributing marks demand distinct endpoints since
each is the opposite outer position in its own triple. Their
required directions for the higher mates are also distinct,
since they are the distinct targets $j+6$ of the contributions
(using the reflected rule for outgoing marks). Count each
target only once. At most one exception is therefore possible,
and none if the unmarked extra is paired with a survivor.

## Counting actual uses of the long pairs

Let $b$ count distinct remaining targets assigned to the marks
outside the reserved pair. Count the long pairs with multiplicity
of endpoints, starting with $10-2h$ places. Subtract each lost
endpoint just proved. This is valid even if the target is
blocked by a different long pair, since that uses a separate
place. Any other way to block the target must also be counted.

To justify the deduction without assuming an actual blocker for
every counted endpoint, use the following order of assignment.
First assign just the targets **outside** the set of §48 and
the direct distance-six contacts. Apply the loss argument to
each assigned mark outside the reserved pair. Now include the
newly lost targets if they have no other long blocker or direct
distance-six contact. Repeat until no new loss arises.

Indeed at a lost endpoint $j+2$ the only other long direction
is $j$, on the target's own line. A nonreserved mark can block
it only at distance six. The two possibilities by §46 are an
outgoing mark at $j+8$ or an incoming mark at $j-4$. The former
would require a triple starting at $j+6$, overlapping the one
starting at $j+4$. The latter has precisely the required positive
triple at $j,j+1,j+2$, since the original contributing mark
was paired with a survivor or another lower ray. Hence the same
loss argument applies at every step. Reflection covers the
other orientation. There are only fifteen targets and each
assignment is retained. For unassigned targets count unused
long endpoints or direct contacts as before.

The reserved pair with a survivor adds at most three targets by
§46, including any newly requested ones. With a full mark it
adds at most two even for the new targets. The lower member's
possible distance-six target shares its basis with one of the
mate's two targets, by §§46 and 49. Any actual long blocker
by that lower member already has a place among the long pairs.
Thus in either case the reserved contribution plus the exception
is at most three. We obtain
$$
 15\le (10-2h)+6-b+b+3=19-2h .
$$
This excludes $h=3$. At $h=2$ we need the exception, since
the reserved pair has a full mark by §68. But the unmarked
extra then lies on a **nonpositive** triple. The exception
requires it on a strictly positive triple. This contradiction
proves the theorem.
