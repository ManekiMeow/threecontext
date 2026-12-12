# The half-turn pair cannot have a unit height

**Theorem 27.1.** In the disconnected case of
[§26](half-turn-contacts.md) one has $H<1$. Thus the half-turn pair
has **two equal squared overlaps** with $x$.

Use the labels, tests and free pairs of §26. A projection line is
permanent for test $i$ if it is eligible throughout that interval,
and optional if it is eligible on a nonempty proper subinterval.
For example, in test 3 the permanent lines are in $[-b,c]$ from its
group direction. A permanent chain uses only permanent lines. The
existence of such a chain will be used only as a necessary condition,
so in proving impossibility we may ignore any extra rules disabling
pairs on eligible lines.

## Removing optional lines

**Lemma 27.2.** If group $i$ has height strictly below $1/\sqrt2$
and some other group $j$ has height below one, test $i$ must have a
permanent chain.

*Proof.* If not, the quadrant must contain at least one optional
free-pair line at every orientation of the test. There must be optional
lines on both sides of the permanent interval, since either side can
be avoided by placing the corresponding boundary sufficiently near
that interval. This requires two distinct new poles. By Lemma 26.2
there are at most three free pairs.

Of two optional pairs on opposite sides call $A$ the one whose line is
permanent for test $j$, and $B$ the one whose line never enters that
test. These are precisely the two possibilities in §26, with the third
group playing the role of the other bordering group. Write $R$ for the
possible remaining pair.

Test $j$ can use only $A,R$. The same is true in test $i$ near the
extreme excluding $B$. Both tests require a chain. A shortest chain
with a single pair requires a unit pair contacting both opposite copies.
A shortest chain with two pairs requires two unequal-height pairs,
since a unit pair contacting either copy also contacts the other.

* If either of these two tests uses a single pair, the other must also
  do so, using the other pair. Indeed no unit pair can contact both
  groups by §26, and only two pairs are available. But at the centre
  of test $i$ no unit pair can give a contact, as the contact cosine
  is at least $1/\sqrt2$. Only $B$ is left and it cannot suffice.
  Use a sufficiently small perturbation if the centre is nongeneric.
* Otherwise each of $A,R$ must supply a contact to each group. The
  two required heights on its line must agree, since their product
  exceeds one. All lines common to these tests lie on the short arc
  between the two group lines, as in §26. On this arc the cosine of
  the distance from one end decreases strictly while the other
  increases strictly. Equality of the two contact heights fixes a
  **single** line. Distinct pairs on one line cannot give a two-pair
  chain, since the intervening factor would be 1.

This proves the lemma.

## Excluding the unit height

Suppose $H=1$. Then $M=\sin a$, $L=\sin c$, and
$\tan a\tan c=1/2$. Test 3 has a permanent chain by Lemma 27.2.
If $a\ge\pi/4$, a chain using at most four pairs gives

$$
L^2\ge \cos^2 c\,\sin^3 a .
$$

The two end cosines are at least $\cos c$ and each intermediate
factor at least $\sin a$. But $\tan^2 c\le1/4<\sin^3 a$, a contradiction.
Thus $a<\pi/4$. Now both tests 2 and 3 have permanent chains, and
every permanent contact in either test requires a height above one.

### Different heights $M>L$

Each test needs two pairs for its end contacts. No free pair can serve
both tests permanently. Only the original line perpendicular to group 1
could do so, and there the requirements $\cot a,\cot c$ differ and
have product two. Hence all four free pairs are used for end contacts,
and at most one new pole is possible. At least one of tests 2 and 3
therefore uses **only original lines** in its permanent chain.

In this test the only possible lines are the perpendiculars to the other
two groups. In fact a pair on the group's own line would supply no end
contact in either test. Of the two available lines only the one
perpendicular to group 1 can carry pairs for the other test. Thus
the chain must use exactly two pairs, one on each line. To see this,
its successive lines alternate. The unshared line can occur only at
an end, since its pairs have already been spent on the two end contacts
of this very chain. If both ends used it the sole intervening pair
would have to be a unit pair. Indeed the two outer contact heights
are identical and their mates have identical heights, so the two
contacts with the intervening line require equal heights there as
well. No such unit pair is available.

For test 3 the resulting product would give

$$
L^2=\cos b\cos c\sin a=(1+L^2)\sin^2 a ,
$$

impossible since $M=\sin a>L$. Thus it is test 2 that uses the
two original lines, giving

$$
M^2=\cos a\cos b\sin c=(1+M^2)\sin^2 c,
\qquad L=M\cos c .
$$

At most three pairs can now enter test 3, since one pair of test 2
lies on the perpendicular to group 3. Hence $L^2\ge\cos^2 c\sin^2 a$
as in §26. This time equality is necessary. It requires three pairs
and both end lines at the unique farthest direction $c$ since $c>b$.
Again the intervening pair would have to be a unit pair. This
contradicts the allocation of all four pairs.

### Equal heights $M=L$

Here $M=L=1/\sqrt3$, $a=c$ and $b<a$. Neither permanent chain can use
only original lines. The possible nontrivial cosine factors on those
lines in test 2 or 3 are $\cos a=\sqrt{2/3}$,
$\cos b=2\sqrt2/3$, and $\sin a=1/\sqrt3$. The first step uses one
of the first two, so the squared product has an even numerator and
odd denominator. It cannot equal $(1/3)^2$.

Each test thus needs its own new pole. At most three free pairs are
available, and each test needs two end pairs. Consequently one pair
is on the shared original line, and the other two are on the two new
lines, each permanent for just its own test. Each permanent chain
uses exactly two pairs. Its first and last factors are at least
$\cos a$, and the intermediate one is at least $\sin a$. This gives

$$
\frac13\ \ge\ \cos^2 a\sin a=\frac{2}{3\sqrt3}>\frac13 .
$$

This last contradiction completes the proof.
