# No contradictory component with just one survivor pair

**Theorem 91.1.** In the real order with five short bases
through 30 rays, every contradictory component $J$ from
[§77](winding-pairs.md) for the choices $L_i,R_i$ contains
at least **two** survivor pairs.

Suppose only $L_j,R_j$ occur in $J$ apart from pairs at poles.
Write $d=d_j$, $c=\cos d$, $h=H_{L_j}^2$, $l=H_{R_j}^2$,
and $m=H_{M_j}^2$. Then
$$
 c^2=hl,\qquad m=\frac{1-hl}{h+l+2hl}
$$
by the unit sum of the three probabilities.

## Two self-implications

Each end of this survivor pair has a path to its complement
using only pairs at poles internally, by simplicity of the
path. Thus each has a conflict returning to itself as in
[§12](rooted-bases.md). Let $r$ count distinct lines of
alternative pairs at poles in the full list, and $f$ count
free pairs there. The poles and alternatives along those
lines cost at least $2r+f$ beyond $x$ and the fifteen originals.
Indeed no pair consists of two originals, since that would
require a class of size at least three. Hence $2r+f\le14$.
Both copies of the $j$ interval must split by §78. In
particular one free pair occurs on the untranslated copy,
so $r\le6$.

Lemma 12.3 gives
$$
 h,l\le\cos^7(\pi/7)<49/100 .
$$
If either exceeds $\xi=\cos^6(\pi/6)=27/64$, its conflict
must use **all six** pole lines, different from its own line.
The inequality $0.902^7<0.49$ suffices for the strict bound.

## When both squares are at most $\xi$

Here $m\ge37/54$, $c\le\xi$ and $d>9/8$ radians.
Pin $M_j$ and remove $L_j,R_j$ as in [§81](both-copies.md).
Let $a$ count distinct free-pair lines interior to the two
$j$ copies other than the middle line. Each costs three of
the $E\le10$ places by [§90](no-eight.md), so $1\le a\le3$.
The pinned line and these cuts divide the copies into $a+3$
pieces. The product of their cosines is at most
$\cos^{a+3}(2d/(a+3))$.

After inserting the boundaries of all copies every uncut
other copy cancels its denominator. Each extra cut in the
remaining intervals costs at least two, and multiplies the
product by at most $(1+\csc d)/2<19/18$, since
$\sin d>9/10$. Even ignoring the entire remaining numerator,
the increase is at most $1/\sin^2 d$. Thus the following
upper bounds hold for the pinned ratio.

| $a$ | upper bound |
|---|---|
| 1 | $((1+c)/2)^2/(1-c^2)$ |
| 2 | $\cos^5(9/20)(19/18)^2$ |
| 3 | $\cos^6(3/8)$ |

All are below $37/54$. In particular the remaining pairs
are soluble, and the forced-choice bound of §81 gives a
contradiction.

## A conflict using all six lines

We may now assume $r=6$, $f\le2$ and some end has square
above $\xi$. In a shortest returning conflict at that end,
every internal pair has both heights strictly between the
starting height and its reciprocal, by §12.

If neither split in $J$ uses $M_j$ both free pairs are
needed for those splits. Then no paid spacing is possible,
since its payment also needs a free pair. By §90 there
are two doubles. All four poles of these doubles must have
pairs and each is the mate of its original. Indeed the cost
$2r+f=14$ is exact, so all poles are used and there is
only one pair per line.

Among the two paths of direct contacts in §79 there is one
of at least two edges. Its initial $L$ and final $R$ are
originals at the doubles. Let $\Delta=\sum_i\delta_i$.
Their product of heights by §79 exceeds
$$
 \frac{\sin\Delta}{\sin^2(\Delta/2)}
 =2\cot(\Delta/2).
$$
Here two positive gap sines have product at most
$\sin^2(\Delta/2)$ and all other factors are at most one
in the denominator. But $\Delta\le\pi/2-d<\pi/6$ since
$c<49/100$. This exceeds the allowed product $1/\xi$
for two originals of internal pairs, a contradiction.

## When the middle member has its mate

Otherwise the six lines include that of $M_j$. The pair
using it is the only pair there. A further pair on that
line would cost two beyond $2r+1=13$. The untranslated
copy has one cut, with at most one further cut across
**all** intervals. Indeed with two doubles at most three
lines can be outside the four frame poles, since an unused
frame pole costs one beyond 13. With one double, one of
the two free pairs is a spacing payment. Then $2r+f=14$
and at most three lines remain after the two frame poles
and the payment. In the two-double case a third interior
line, if present, cannot be free, as that would consume
the place for the unused pole. Thus in either case a
further cut can only be on another middle line.

We claim $\min(h,l)\le\xi$. Otherwise take the endpoint
corresponding to the smaller of $a_j,b_j$, so its contact
with $M_j$ traverses a projective angle at least
$\pi/2-d/2>3\pi/10$, since $c>\xi$ gives $d<2\pi/5$.
The shortest returning conflict uses the pair at $M_j$.
It must use the contact with $M_j$ as its first or last
step, since one can shorten to that contact on whichever
side meets $M_j$.

For detail, the contact walk on the projective lines has
odd winding and no internal return to the starting line.
Decompose it into simple cycles by cutting at repeated
vertices, as in Lemma 12.3. An odd cycle must use seven
lines, as a shorter one would give a product at most $\xi$.
So it includes the starting line and retains the specified
contact. The sum of its seven short angles is at least
$\pi$. By concavity of log cosine, with one angle at least
$3\pi/10$ its product is at most
$$
 \cos(3\pi/10)\cos^6(7\pi/60)<\xi .
$$
Indeed the maximum decreases as the specified angle
increases beyond $\pi/7$. This proves the claim.

We now have $c<23/50$ and $m>59/100$ by substituting
$\xi,49/100$ in the initial formula. Pin $M_j$ again.
The two copies have only four pieces together, and at
most one other angle is split. The ratio is bounded by
$$
 ((1+c)/2)^2(1+\csc d)/2
 < (73/100)^2(1+8/7)/2 < 59/100 .
$$
The forced-choice bound again gives a colouring. This
proves the theorem.
