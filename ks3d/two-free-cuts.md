# Two splits on pairs of extras require at least nine rays

In the notation of [§83](one-middle-cut.md), a free pair
means two alternatives at a pole neither of which is a survivor.

**Theorem 86.1.** If $E=8$, at least one split pair of $J$
contains an original middle member.

Suppose none does. There are just two splits, each costing
three. We first verify that these two free pairs cannot
themselves stop a middle window. Use the pole choices of §82,
selecting unpaired poles unless forced by a chosen survivor.

* If the splits concern different survivors, only a split on
  the line of a chosen middle member matters. A contact to
  a different middle member is excluded by §80. There is
  one possible change in Lemma 80.2. An interval outside $J$
  could now contain a new pole with a survivor mate, cutting
  one copy. Retaining just the uncut copy gives
  $T\le(1+T)^2\cos d_i/4$. Thus
  $\sqrt T H_{M_i}\le(T-1)/\sqrt8$, still below
  $(3/5)\sqrt{(T-1)/(2T)}$ for $1<T<8/5$.
* If both concern $j$, an unpaired split pole can matter only
  on the line of $M_j$. In this case §81 still applies. Its
  forced-choice argument would have to be adjusted if a new
  cut occurred inside the $j$ copies, but here a new line
  would cost three, since the line of $M_j$ is already cut.
  If the two poles are perpendicular, select the pole in
  the window quadrant and the active alternative in that
  quadrant. Whether the selected line
  is on the middle or the untranslated copy, the absolute
  horizontal dot product with any $M_i$, $i\ne j$, is
  $\sin C$ or $\cos C$ for one of the arcs between their
  residues. This is at least $\sin(s+\theta)$ using the
  portions of the two intervals on the appropriate arc.
  Thus the proof of §81 for perpendicular split lines applies
  to either line and either sign. For target $j$ itself, if
  the line is that of $M_j$, the unique perpendicular on
  it would be its mate and cannot occur in a free pair.
  If neither split line is its line there is one potential
  exception, addressed below.

## The two spare rays

At a double a sole original mate can always be settled as
in §83. Two mates at the same double are covered by §85
when no other pair can block a missing test. A free pair
at a double can be disabled unless its own original member
is chosen. This allows just one target, since an outer
member occurs in just one middle window. The same holds
for a second free pair at a payment pole. A new pole costs
at least two and can only support the mate of its original.
The only way to have two targets blocked by one additional
free pair is on a line of $M_0$ after renumbering. Such a
pair requires an existing pole, necessarily a split pole.

## The potential exception

If the two split lines are perpendicular but miss the line
of $M_j$, we can dispose of the potential exception above by
using **all five middle members**. Choose the pole that
activates the middle copy and its positively oriented member.
It is compatible with $M_j$ and the others by §81. All the
spares just listed can be settled on this choice except two
mates at a double. Indeed neither split pole has an original
contact, so a free pair at the pole of a middle member is
unaffordable here.

Suppose there are two mates at a double, numbered as in §84.
Unless target $j$ lacks an original contact and the split
blocks it, §85 applies. The window at $j$ includes $R_{j-1}$
and $L_{j+1}$. Their directions enclose the entire negative
of the middle copy, since the angles either side of $-M_j$
are $a_j+\delta_{j-1},b_j+\delta_j$ in projection.
Thus the blocking member of the split points into that
negative copy. Write $d=d_j,w=\sec d,F$ as in §81, and
measure $s$ on the middle copy from its start. Contact implies
$$
 1\le \frac{T H_{M_j}^2}{\cos^2(s-a_j)}
 \le\frac{T\tan^2 d}{4F}\le\frac{(1+w)(w^2-1)}8 .
$$
The middle bound follows from
$$
 \sin d\cos(s-a_j)=
 \cos s\sin b_j+\cos(d-s)\sin a_j
$$
by arithmetic and geometric means. Thus $w>9/5$.
With $p=\sin d>4/5$, for $l\ne j$ we have
$$
 H_{M_l}^2\le\frac{1-p}{2p}
 =\frac{1}{2w^2 p(1+p)}<\frac{p^2}{w^2}.
$$
Both $H_{L_j},H_{R_j}$ lie between $1/w$ and $1$ by §77
and $T\le(1+w)^2/4$. Therefore **neither can supply a
common window contact** to a neighbouring target. That
would require a projected magnitude at least $p$.

* For $j=0$ the double supplies no original window contact,
  so at least two of $2,3,4$ must be covered by its mates.
  The central equation would give
  $H_{M_3}=H_u\cos\gamma\ge p/w$, impossible. Both side
  targets are thus missing. Since $u$ cannot contact $M_1$,
  we have $M_1\perp L_2$. The side equation of §85 forces
  $\alpha>\pi/4$, whereas $\alpha\le\pi/2-d$.
* For $j=2$, target 1 cannot contact $L_2$, so it contacts
  $u$. Then $\bar u$ cannot cover 4 by §84, nor can both
  mates cover 3 by §85. There must be at least one other
  missing target besides 2, a contradiction.
* For $j=3$, suppose by reflection that 2 is missing as
  well. Its mate contact excludes $v\perp M_0$, so
  $R_4\perp M_0$. Now 4 cannot contact $L_0$ and cannot
  contact $R_3$. Thus both sides are missing. As in §85
  this forces $M_1\perp L_2$ and both $\alpha,\beta>\pi/4$.

Reflection covers $j=1,4$. This settles the exception.

## A second free pair on the line of a middle member

The ray $y$ pointing as $M_0$ in this pair must contact both
$M_2,M_3$. We must have $k=2,D=3$, so there is no spacing
payment and all other targets have original contacts. Reflect
so $M_0\perp L_1$. Then $M_1\perp L_2$, since the two bases
0 and 1 already have their unique contact. Thus
$$
 H_{M_0}>H_{M_1}>H_{M_2}.
$$
Indeed the successive ratios of smaller to larger are
$\sin a_{i+1}/\cos b_i$ with $\delta_i=0$.

We can replace $M_0$ by $R_0$ among the five middle choices.
This original is compatible with all the other middle members.
It cannot contact $M_1$, and
$H_{R_0}H_{M_2}<\sin b_0<\sin(b_0+d_1)$ excludes a
contact with $M_2$. The other two projected products are positive.

If the pole at $M_0$ is unpaired, select it, disabling both
pairs. Only another split pair at $M_l$ could matter, in which
case take its member pointing as $M_l$. It is safe with the
other middle members by §80. For $l=1$, the contact
$M_0\perp L_1$ itself is impossible. Indeed $H_{L_1}\le\sqrt T$
and $\cos b_0\ge\sin(a_0+a_1)$, so Lemma 80.2 gives exactly
this exclusion using $\theta=a_0,s=a_1$ and §80's lower bound
on $\tan a_1$. For $l=2$ the projected magnitude
$\sin(b_0+d_1)$ is below $1/T$. In fact
$$
 \tan(a_0+d_2)>\tan a_0+\tan d_2
 >\tfrac56(2+T)X>(1+T)X=\sqrt{T^2-1}
$$
by §80, and $b_0+d_1\le\pi/2-a_0-d_2$.
Both $R_0$ and the split ray have heights at least
$1/\sqrt T$. This settles the unpaired case.

Otherwise the other split pole is perpendicular to the one
at $M_0$. Return to middle window 3, consisting of
$M_1,R_2,L_4,M_0$, with target $M_3$. Keep the first split
ray pointing as $M_0$ but take $\bar y$ instead of $y$ in
the second pair. It cannot contact $R_2$, since together with
$y\perp M_2$ this would give a square on distinct rays.
It also cannot contact $M_1$. Indeed $H_y>H_{M_0}$ since
$y\perp M_2$ and the original product with $M_2$ is strictly
negative. Yet a contact at $M_1$ would give
$$
 H_y=\frac{H_{M_1}}{\sin(b_0+a_1)}
 =\frac{H_{M_0}\sin a_1}{\cos b_0\sin(b_0+a_1)}<H_{M_0}.
$$
Consequently $\bar y$ must contact $L_4$. Now select all
middle members with the same pair choices. The only new
possible conflict is $\bar y$ with $M_4$, impossible after
its contact with $L_4$.
