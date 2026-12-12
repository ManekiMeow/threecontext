# A disconnected five-basis graph forces a special shape

**Theorem 26.1.** Let $h_x=5$ in a real KS set of at most 30 rays,
with $G_x$ disconnected. In the two-vertex component of
[§25](no-isolated.md), the three squared overlaps with $x$ in either
basis must include **two equal values or a value of $1/2$**.

The proof works with an inclusion-minimal family as well. Its first
step is a contact bound that counts both ends of each obstruction,
averaging only over the rotations in which the given choices are forced.

## Budget for the half-turn pair

By [§23](survivor-components.md) the two bases are related by a half-turn
about $x$. Label their opposite copies by groups $1,2,3$. Write their
heights in decreasing order as $H\ge M\ge L$, with corresponding class
gaps $a,b,c$ between groups $12,23,31$. Thus

$$
HM=\sin a,\qquad ML=\sin b,\qquad HL=\sin c,
\qquad a+b+c=\pi/2,\qquad a\ge c\ge b.
$$

In particular $H\le1$ by §23. Call the poles of these three classes
original. All six exist. A **free pair** here means a pair of alternatives
at a pole with neither ray in any of the five survivors. Write $p$ for
their number and $u$ for the number of poles outside the original six.

**Lemma 26.2.** At most one occurrence is repeated among the five
survivors. Consequently

$$
n\ge 21+2p+u,\qquad 2p+u\le9 .
$$

*Proof.* No two components share a ray, as in §25. A repeated ray in
the three-vertex component needs a class of size five, hence one of the
three original classes. The half-turn pair contributes opposite directions
on one line. The table of [§18](frame.md) therefore puts all three other
occurrences on the perpendicular line, two in the same direction and one
opposite. If this happens at two classes, the same two bases have to share
both rays. Indeed the signs on the two lines must be matched so that the
two directions in each basis have negative dot product. Hence the two
repeated directions belong to the same two bases. Two shared rays determine
the third, a contradiction. Count $x$, the poles, at least fourteen
different survivor rays and the disjoint free pairs.

## Two contacts per height below one

For group $i$ use the open interval of quadrants $Q$ in which the
opposite copies of $i$ are the **only** eligible members of the half-turn
pair in $Q\cup(-Q)$. For group 1 put its positive direction at zero.
The quadrant must contain the three directions

$$
-c,\quad 0,\quad a .
$$

Indeed the other two groups' lines must be excluded, so their perpendiculars
must be included. This gives an interval of length $b$, and similarly for
the other two tests. In each test, §23 requires a chain joining the
opposite copies, with only free pairs internally. When the height $H_i$
is below one there is no direct edge, so **both copies need a contact**
with an active free pair.

For a free pair whose projection line is at distance $d<\pi/2$ from
the group line, the required contact height is $T=\cos d/H_i$. Only
one orientation contacts each copy. A unit pair (both heights one)
can supply two contacts. A pair of unequal heights supplies at most one.
The group's own line cannot supply a contact in a free pair, since the
perpendicular member would already have the group ray as mate.

Here is how one projection line can enter different tests.

* An original line perpendicular to group $j$ is available in the two
  other tests. The two required heights have product strictly above one
  and are equal only if the two tested groups have equal heights, by the
  calculation in [§14](quarter-turn-count.md). On the other original
  line of that class no test can use a contact.
* For a new class in the gap $a$ put its angle $\theta$ strictly between
  0 and $a$. The line at $\theta$ is always in test 1, never in test 2
  and in test 3 for **only part** of its interval. The perpendicular line
  is always in test 2, never in test 1, and is in test 3 for the remaining
  part. This follows by moving the free boundary of test 3 through the
  gap $a$ modulo a quarter-turn. The two possible tests of the first
  line have contact distances $\theta$ and $\pi/2-c-\theta$. Thus the
  two cosines multiply to strictly more than $\sin c=HL$, since the
  distances are positive with sum $\pi/2-c$. Again the two requirements
  have product greater than one. Reflect or relabel for all other lines.

**Lemma 26.3.** Each free pair supplies at most two contacts in total
when the counts in the three tests are averaged over their respective
intervals and added. To attain two it must either be a unit pair
contacting a group throughout its interval, or be on an original line
serving two groups of equal height.

*Proof.* A unit pair cannot meet two different requirements since their
product exceeds one. An unequal pair supplies at most one per test and
can serve at most two tests. To attain two it needs two contacts available
throughout their intervals. This requires an original line. The heights
cannot be reciprocal, so the requirements must coincide.

## Excluding three different heights below one

Suppose $1>H>M>L$. Each of the three groups needs both contacts, so
$p\ge3$. Equality would require three unit pairs, each serving a group
throughout its interval. This is impossible for group 3. Its permanently
available lines lie in $[-b,c]$ measured from its own direction, so their
contact heights are at least $\cos c/L>1$ since $c<\pi/4$ and
$L<1/\sqrt2$.

By Lemma 26.2 we have $p=4$ and at most one new pole. Choose the three
quadrants so any new line is excluded in its optional test. Now each
free pair supplies contacts to at most one group. Group 3 needs two
pairs. Thus groups 1 and 2 each have to use just one, necessarily a unit
pair. In particular

$$
M\ge\cos a
$$

since no permanently available line of group 2 is farther than $a$
from its direction. The unit pair serving group 1 cannot even be active
in test 3. A new line was excluded from its optional test. An original
one giving $H$ as its cosine must be perpendicular to group 3 since
$H>M\ge\cos a$.

Consider the shortest chain in test 3. It can now use at most **three**
free pairs. All their active projection lines lie in $[-b,c]$. The
telescoping product of [§22](angular-products.md) gives

$$
L^2\ \ge\ \cos^2 c\,\sin^2 a.
$$

Indeed the initial and final factors are at least $\cos c$, and the
at most two intervening factors are at least $\cos(b+c)=\sin a$.

The orthogonal basis gives the strict reverse inequality. Set $s=H^2$,
$t=M^2$. Summing the three squared overlaps gives
$L^2=(1-st)/(s+t+2st)$. Consequently

$$
\cos^2 c\,\sin^2 a-L^2
=\frac{s t^2(1+s)^2+st-1}{s+t+2st}
>0.
$$

In fact $M\ge\cos a$ says $t(1+s)\ge1$, so the numerator is at least
$s(1+t)-1>0$ by $s>t$. This contradiction proves Theorem 26.1.
