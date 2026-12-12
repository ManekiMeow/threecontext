# Four surviving real bases require 31 rays

**Theorem 17.1.** If the orthogonality graph of a real three-dimensional KS set
has a vertex $x$ with $h_x=4$, the set has at least **31 rays**. This is sharp.
Consequently every real KS set of at most 30 rays satisfies, at every vertex,

$$
h_x=b_{\rm tot}+m_x-\sum_{v\in N(x)}m_v\ \ge\ 5,
$$

where $b_{\rm tot}$ counts all bases and $m_v$ counts those containing $v$.
The [31-ray example](found_sets.json) has $h_x=4$ at $(0,0,1)$.

The proof combines the following steps.

1. [§12](rooted-bases.md) forces four quarter-turns of one basis and six
   horizontal poles, a 19-ray core with two continuous parameters.
2. [§14](quarter-turn-count.md) and [15](quarter-turn-poles.md) count
   twelve failed colourings. Through order 30 there must be a unit height
   or a gap of $\pi/4$.
3. [§16](unit-height.md) deals with the unit height, leaving only a gap of
   $\pi/4$. Below we treat the whole of this last curve, including its endpoint.

## Four expensive tests

Suppose the order is at most 30. Let the gap between groups 1 and 2 be $\pi/4$.
Write their heights $H\ge M$, and the height of group 3 as $L$. The gaps
from 2 to 3 and from 3 to 1 modulo $\pi/2$ are $b,c$ respectively. Then

$$
HM=1/\sqrt2,\qquad ML=\sin b,\qquad HL=\sin c,\qquad
b+c=\pi/4,\qquad H\le1.
$$

In particular $H\ge M\ge1/\sqrt2$, $c\ge b$ and
$L^2=\sqrt2\sin b\sin c\le\sqrt2\sin^2(\pi/8)<1/4$.

Use the four rotated quadrant tests of **group 3** from [§14](quarter-turn-count.md).
Relative to the positive copy of 3 at angle zero, the selected copies of
groups 2 and 1 are at $-b,c$. Add the opposite copy of group 3. It is
compatible with the three selected core rays, since $b,c<\pi/4$ and $L<1$.
It completes the selection of one member of each of the four pole-free bases.
As usual if the new copy's mate in a plane through $x$ is present, deselect it.

Any additional unpaired pole can be selected to remove its pairs of alternatives.
Do the same for the occupied side of any additional pole pair with alternatives
only on that side. At most one further pair of poles with alternatives at both
ends is possible. If present, choose its projected direction nearest to zero
modulo $\pi/2$, of signed angle $\delta\in[-\pi/4,\pi/4]$. A quadrant can
contain this direction and $[-b,c]$ since their total span is less than $\pi/2$.
Rotate this choice with the test.

A blocker at projected angle $\alpha$ in this quadrant requires height

$$
T_\alpha=\cos\alpha/L,\qquad \alpha\in\{-b,c,\delta\}.
$$

It cannot be on the line of the tested group, where the only possible contact
was just removed. Each $T_\alpha>\sqrt2$, so the mate has height below $1/\sqrt2$.
Both rays cost extra. At the original lines the only possible core mates would
have height $M$ or $H$, too high. At the new poles there are no core mates.
The high member can stop at most one of the four rotated tests and the low member
cannot stop any. Hence we need **four distinct pairs of extra rays**, costing eight
of the eleven available places. Call these four pairs the blocking pairs.

## Away from the unit height

Suppose $H<1$. Set $x$ to one and select the four copies of group 1.
Alternatively select $x$ and all four copies of group 2. Each selection is
independent and meets all four pole-free bases.

For group 1, failure to extend requires an
implication chain from a selected copy to a ray perpendicular to a selected copy.
Use a shortest such chain, as in [§12](rooted-bases.md). Every internal pair
must have both heights strictly above $H$, since heights increase strictly
and equality at the final contact allows truncation. No blocking pair can occur.
No pair with a core member can occur either, by maximality of $H$.

Every internal pair needs two extra rays. There are only
three places left, so the chain uses a single pair. Its two members must contact
copies of group 1 with the same projection line. Indeed if the copies project
onto perpendicular lines, the two absolute horizontal dot products multiply to
at most $1/2$, whereas they must multiply to $H^2\ge HM=1/\sqrt2$.
Thus they are equal, and the pair has unit heights. Its horizontal line makes
angle $\arccos H$ with one of the lines of group 1.

Now select **group 2**. Take the four high members of the blocking pairs.
Their height products with the selected copies exceed one, so they are
compatible. At most one extra ray remains outside the four blocking pairs
and the unit pair. If it is the mate of an unselected core copy, select it.
Its height is greater than 1. For a group 3 mate its product with $M$ exceeds
one, while a group 1 mate gives $M/H>HM=1/\sqrt2$, larger than the absolute
horizontal dot product between groups 1 and 2. Thus this choice is also safe.

The unit pair cannot contact group 2 at all. Otherwise its horizontal line
would be at angles $A=\arccos H$ and $B=\arccos M$ from two lines separated
by $\pi/4$. Both angles are strictly between zero and $\pi/4$, so
$A+B=\pi/4$. But then $\cos A\cos B>\cos(A+B)=HM$, impossible.
Choose either unit member. All other selected alternatives have height above
1, so the colouring is complete. This excludes $H<1$.

## The Conway–Kochen endpoint

We are left with $H=1$, $M=1/\sqrt2$, $L=1/\sqrt5$,
$\tan b=1/3$, $\tan c=1/2$. Here selecting all four copies of group 1
would violate orthogonality. Instead we repair the tests at $x=0$.

### When only the original poles matter

For each test start from its quadrant selection and the opposite copy of group 3,
removing the mate as before. In each active one of the four blocking pairs take
the **low** member regardless of sign. The three active lines are separated by
at most $\pi/4$, so every absolute horizontal dot product is at least $1/\sqrt2$.
The low members have height strictly below this, and all core heights are at most
one. Thus the low members are compatible with one another and the selected core.
As always each alternative is perpendicular to just its own pole, which is zero.

Any remaining conflict thus requires an extra ray outside the four blocking
pairs, **selected by the original quadrant**. A fixed such ray is selected in
just one of the four rotations. Hence we need at least four more rays.
This would give $19+8+4=31$.

The [exact replay](check_structure.py) shows where all twelve are spent in
Conway–Kochen. In one orientation the added ray $(2,1,-1)$ conflicts with
$(1,0,2)$. Switching to $(2,0,-1)$ meets every basis once, but now conflicts
with $(1,1,2)$. Quarter-turns of these last three rays account for exactly
the twelve rays outside the core.

### When two new poles both have alternatives

There is room for the four blocking pairs, the two poles and at most one
further ray. Thus every pair of two extra rays is a blocking pair, and at least
one occurs at each new pole. We can avoid any leftover ray in a test by rotating
the test so its pole is selected, if it is paired with an old ray. An additional
unpaired pole is harmless. There is always a choice of rotation, since the four
rotations take each original pole into the quadrant twice.

First suppose $-b\le\delta\le c$. The three original active directions and
the new one still span only $\pi/4$. Select the low member of each active
blocking pair. The height bound shows that they are mutually compatible and
compatible with the selected core, independently of their signs. This repairs
the test.

Otherwise we can also use the **other** representative of the new line
modulo a quarter-turn, by moving the boundary of the quadrant while retaining
$[-b,c]$. Its absolute angle is $\pi/2-|\delta|$. The new required blocking
height is $\sin|\delta|/L$ instead of $\cos\delta/L$. The two heights cannot
be reciprocal, because

$$
\sin|\delta|\cos\delta\ge\sin b\cos b=3/10>L^2=1/5 .
$$

Unless $|\delta|=\pi/4$ they are also unequal. Then no pair at the two new
poles could block any test in this second choice. The old lines have at most
two blocking pairs and the one possible leftover ray cannot block a test by
itself, since all blockers require an extra mate. This is impossible.

Finally let $|\delta|=\pi/4$. The four pairs must each stop exactly one test,
and their four tests must be distinct. Changing the representative leaves the
old pairs' tests unchanged and shifts the test of **each** new pair by the
same quarter-turn, since the two admissible directions are $-\pi/4,\pi/4$
relative to the tested copy. The set of tests stopped at the new poles must
therefore be invariant under a one-step cyclic shift. It is nonempty, so all
four blocking pairs are at the new poles.

Take the representative $-\pi/4$, on the side of the smaller gap $b$. Choose
the low members of all active pairs, of height $\sqrt{2/5}$. These all lie
on the same projected line and are mutually compatible. The absolute horizontal
dot products with the three chosen groups are respectively

$$
\cos(\pi/4+c)=1/\sqrt{10},\qquad
\cos(\pi/4-b)=2/\sqrt5,\qquad
\cos(\pi/4)=1/\sqrt2 .
$$

None equals $\sqrt{2/5}$ times the corresponding height $1,M,L$.
So the test is repaired also in the last case. This proves Theorem 17.1.
