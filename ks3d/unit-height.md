# A unit height forces the Conway–Kochen shape

**Theorem 16.1.** Suppose a real KS set has at most 30 rays and $h_x=4$.
If one of the three heights in [§12](rooted-bases.md) equals 1, the three
squared overlaps with $x$ are $1/2,1/3,1/6$ in some order.

In conjunction with [Theorem 15.1](quarter-turn-poles.md), this reduces all
four-basis candidates to **one** curve, a gap of $\pi/4$.

## Eight tests remain

Order the three heights $1,M,L$ with $M\ge L$. Put group 1 at zero and the
other two at $a,a+b$ modulo $\pi/2$, reflecting as needed. The gaps satisfy

$$
M=\sin a,\qquad L=\sin c,\qquad ML=\sin b,\qquad
a+b+c=\pi/2,\qquad \tan a\tan c=1/2.
$$

Thus $a\ge c>b$, since $M<1$. We shall exclude $a\ne\pi/4$. The case $a=\pi/4$
is exactly the stated shape, by §12.

Use the four rotated tests of [§14](quarter-turn-count.md) for each of groups
2 and 3. Their added copy is compatible with the selected core rays because
neither tested height is 1 and no gap is $\pi/4$. In particular the tests
always select exactly one end of the active pair of group 1. The required
blocking heights on the original lines are

| projected line of | test 2 | test 3 |
|---|---|---|
| group 1 | $\cot a$ | $\cot c$ |
| group 2 | — | $\cos b/L$ |
| group 3 | $\cos b/M$ | — |

On the first line the product is 2. Neither value is 1. The last two entries
exceed 1. Thus a test of group 2 needs two extra rays, as does a test of
group 3, with just two possible exceptions.

* If $a=c$, an extra pair on a line of group 1 can stop one test of each group.
* If $M\cos b=L$, the blocker on a line of group 2 can be paired with a core
  ray. This costs just one extra ray for a test of group 3. The other way round
  is impossible since $L\cos b<M$.

## At the additional poles

As in §14 only one further perpendicular pair of poles can matter. If present,
let its horizontal direction be $\theta$ modulo $\pi/2$. For each of the two
tested groups $\ell$ take the nearest representative of this direction to its
central angle. This is possible in the quadrant test. The two sides of the
required interval are the two gaps adjacent to $\ell$, and any new line outside
that interval can be represented on either side by moving the boundary.
When $a>\pi/4$ we specify the choice separately below, since a line **inside**
the interval is compulsory, even at distance greater than $\pi/4$.

Write $d_2,d_3$ for the resulting distances. The required heights at both new
poles are $T_2=\cos d_2/M$ and $T_3=\cos d_3/L$. Each orientation stops at
most one test per group, and each pair of alternatives has reciprocal heights.

**If $a>\pi/4$**, put $t=\tan a>1$. Then $\cot c=2t$, $M>1/\sqrt2$ and
$L<1/\sqrt5$. On group 3 take the nearest orientation, so
$T_3\ge 1/(\sqrt2 L)=\sqrt{(1+4t^2)/2}$. For group 2 use the nearest when
free, giving $1/t\le T_2\le 1/M$. Hence $T_3$ exceeds both $T_2$ and $1/T_2$.
Also $M\cos b>L$ since $b<c$. Each new pair can stop at most two tests, and
to stop two requires $T_2=1$. If there are $R$ new pairs of alternatives at
the additional poles, $2\le R\le4$. Together with the old lines they can stop
at most

$$
2R+\lfloor(9-2R)/2\rfloor=R+4
$$

tests. Equality at eight would use all four pairs solely for tests of group 2.
Without additional poles the old lines stop at most five tests. Thus $a>\pi/4$
is impossible.

For the rest assume $a<\pi/4$. Both new requirements are strictly above 1
with the nearest convention. A new pair stops at most one test unless $T_2=T_3$.

## The single-ray exception

Suppose $M\cos b=L$. Give weight 2 to each test of group 2 and 1 to each
test of group 3. This totals 12 and the old lines cost at least this much
per covered set of tests. We show that both requirements at the new poles
can be made different and above 1, so a new pair also stops weight at most two.

If the nearest choices give equality then
$\cos d_2/\cos d_3=M/L=1/\cos b$, so $d_2<d_3$. For $\theta$ between groups
2 and 3 the ratio is strictly below $1/\cos b$. Between 3 and 1 the third
group is closer since $c\le a$. Between 1 and 2, $d_2=a-\theta$ and
$d_3=\min(d_2+b,\pi/2-b-d_2)$. The value $d_2+b$ gives a ratio strictly
above $1/\cos b$. Hence $d_2+d_3=\pi/2-b$, with $d_3<\pi/4$.
Group 3 can use the other representative. Its new required height $\sin d_3/L$
differs from $T_2$ and exceeds 1. Indeed $d_3>(a+c)/2>c$. This excludes
the single-ray exception.

## Unequal angles without the exception

Now let $a>c$ and $M\cos b\ne L$. Each old test costs two. To cover eight,
the preceding count forces four new pairs, each stopping two tests. Hence
$T_2=T_3=T>1$. At each new pole both opposite directions must have a
blocker of height $T$, paired with a ray of height $1/T$.

In a test of group 2, instead of selecting the new alternatives in the quadrant
choose **both low members** at the active new line. They are compatible with
each other and with both selected copies of group 2. At most one extra ray
outside these four pairs and the new poles remains. If it belongs to a pair
at an original pole, take a rotation of the test with that pole selected,
so the extra ray is zero. Such a rotation exists independently for each tested
group. Any further unpaired pole can be selected as in §14.

The new line lies either between 1 and 2 or between 2 and 3, since $d_2<d_3$.
Use representatives of the selected directions at $0,a,a+b$ in the test
of group 2. If $0<\theta<a$, neither low member can conflict with group 1
or 3. Such a conflict would require equality in one of

$$
\cos(a-\theta)\cos\theta \ \ge\ \cos a>M,\qquad
\cos(a-\theta)\cos(a+b-\theta)\ \ge\ \cos a\sin c>ML.
$$

If $a<\theta<a+b$, the analogous product for group 3 is at least
$\cos b>\sin b=ML$. Only group 1 can prevent the extension, requiring
$\cos\theta=1/T$. Repeat with group 3 as the tested group, where the three
selected directions are at $a,a+b,\pi/2$. The same product excludes contact
to group 2, so $\sin\theta=1/T$. These two equations give
$\theta=\pi/4$ and $T=\sqrt2$. Then $\cos(\pi/4-a)=\sqrt2\sin a$, forcing
$a=\pi/4$, a contradiction.

## Equal angles

Here $M=L=1/\sqrt3$. First suppose there are additional poles with alternatives
on both sides. Unless $T_2=T_3$ they cost at least two rays per test, so even
allowing one ray per test on the old lines the maximum is
$R+9-2R<8$. Equality of the two required heights places the new direction
midway along the gap $b$. The other midpoint is the old line of group 1.

Each alternative pair now costs two and stops at most two tests. There are
at most four such pairs after paying for the new poles. Thus all four must
stop two tests each. The only possible heights of the blockers are
$\sqrt2$ on the old line of group 1, and
$T=\sqrt3\cos(b/2)=1+1/\sqrt2$ on the new line. Any leftover single ray can
again be avoided by rotating the test.

In a group 2 test select the lower members of all these active pairs.
On the old line their height $1/\sqrt2$ gives no conflict with the core,
since the three heights needed for contact are $1,\sqrt2,1$.
On the new line $1/T$ differs both from $T$ and from the required group 1
height $1/\sqrt2$. Two low members on the same line cannot conflict, and
on different lines their height product $1/(\sqrt2 T)$ is strictly below the
absolute horizontal dot product $1/\sqrt2$. This gives a colouring.

Finally suppose only old poles are needed. Take a group 2 test and try to
extend its four core choices to the active pairs. Use the implication argument
of [§12](rooted-bases.md). Failure requires a chain between chosen copies
with at least two factors strictly between zero and one, as in Corollary 13.2.
Oriented along the three selected directions in one quadrant, implications
preserve the sign of a projection and a terminal perpendicular contact reverses
it. Thus one endpoint must be the added copy of group 2. The required product
is $1/\sqrt3$ or $1/3$. The only factors are

$$
\cos a=\sqrt{2/3},\quad \cos b=2\sqrt2/3,\quad
\cos(a+b)=1/\sqrt3.
$$

The factor adjacent to the added copy is one of the first two. Squaring the
product therefore leaves a factor of two in its numerator, impossible. This
completes the proof.
