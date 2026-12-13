# A split pair containing the middle member

Continue [§99](three-cut-angles.md). Suppose $M_j$ belongs
to a split pair of $J$. In addition assume that the other
two splits lie on perpendicular lines at a common residue
different from that of $M_j$. Thus the untranslated copy
has one cut, with gain $F$ in the notation of §99, and
the middle copy has two cuts. Write $B\le wG$ for the
gain on the latter copy.

**Theorem 100.1.** None of the three split lines has a
pair in $J$ contacting any $M_i$ with $i\ne j$.

## The stronger gain inequality

We claim
$$
 1\le FG^2 . \tag{1}
$$
If there is only one pair of $J$ at the untranslated cut,
the joined walks of [§96](paired-walks.md) give
$1\le F B^2/w^2$, proving (1).

If there are two pairs there, the three splits and this
extra pair cost at least ten. Thus $E=10$, there are two
doubles and no spacing payment, and there are just three
pole lines in the entire pair problem. In fact whenever the
two places left after these splits buy one more free pair
at a split pole, we have
$$
 w<9/4,\qquad T<143/48<3. \tag{2}
$$
To see this, pin $M_j$ as in [§92](one-per-path.md).
Its line is already present, there are no other interior
cuts, and the five pieces of the $j$ copies give
$$
 1-2/w^2\le Q=\frac{1+1/w}{2}G
 \le \frac{(w+1)(2w+1)}{6w^2}.
$$
This requires $4w^2-3w-13\le0$. Use §99 for the bound
on $T$.

With only three pole lines a returning conflict would need
$T\ge4$ by Lemma 12.3. Without one, the combined crossings of
[§94](three-copies.md) give $1\le FB\max(F,B)/w^2$.
If $B\le F$ this is impossible since $F^3\le t^3<w^2$
for $1<w<3$. Hence $1\le FB^2/w^2$ again, giving (1).

## No other middle target

At the middle residue itself use Proposition 99.2. At the
other residue a contact to a different middle member needs
$$
 4UF<T\le wFG,\qquad U<V=\frac{2w+1}{12}
$$
by §99. As a function of $U$ the factor
$(1+U)/(1+U^2/A^2)$ increases up to $w-1$, which exceeds
$V$ for $w>33/20$. With $G_0=(2+1/w)/3$ this gives
$$
 FG^2<\frac{(1+V)G_0^2}{1+V^2/A^2}<1 .
$$
Indeed with $z=w-1\in(0,2)$,
$$
 432w^2 A^2\left(1+V^2/A^2-(1+V)G_0^2\right)
 =3(3-7z)^2+z^3(324+44z-32z^2)>0.
$$
This contradicts (1).

## One extra free pair

**Corollary 100.2.** In the setting of Theorem 100.1,
the remaining places cannot buy a further free pair
at any of the three split poles.

Use all five middle choices at $x=0$. They are independent
by [§82](seven-interior.md). By the count for (2) there are
no alternatives elsewhere. We can activate either one of
the two perpendicular lines by selecting the pole on that
line. If the further pair is on one of them, activate the
other. Take the member there compatible with $M_j$. By the
theorem it is compatible with all the middle choices.
The pair containing $M_j$ is already met.

It remains to consider the extra pair on the line of $M_j$.
One of its members $y$ is compatible with every middle choice.
Neither can contact $M_j$, whose mate is already used.
To block both, two distinct other middle members would
be needed. The product of the contact magnitudes would be
the product of these two middle heights, since the new heights
are reciprocal. Both magnitudes are at least
$\min(\sin a_j,\sin b_j)\ge 1/T$ by the arc comparison
of §99 and the three height bounds of §77. Yet for different
$i,l$ away from $j$, as in [§83](one-middle-cut.md),
$$
 H_{M_i}H_{M_l}\le \frac{R^2}{16\cos R}
 <1/9<1/T^2,\qquad R=\pi/2-d<2/3 .
$$
Here $\sin(2/3)>20/33$.

If $y$ points as $M_j$, on either perpendicular line take
the member with nonnegative projected dot product with $M_j$.
If $y$ points oppositely and **both** lines are blocked,
on each line one member must contact $M_j$ and the other $y$.
Thus for each line the squared projected magnitude with $M_j$
equals $H_{M_j}H_y$. The squares sum to one, so both are
$1/2$. The two residues must be separated by a quarter of
a half-turn. But by (2),
$$
 \sin(d-\pi/4)<\frac{\sqrt{65}-4}{9\sqrt2}
 <48/143<1/T\le\min(\sin a_j,\sin b_j).
$$
Thus even the farther boundary of the $j$ interval is less
than $\pi/4$ from its middle residue. Some choice works,
giving a colouring in all cases.
