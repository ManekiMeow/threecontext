# The two remaining allocations at eight rays

Assume $E=8$ in [§87](complementary-cuts.md).
In the large interval $j$ we have the split pair containing
$M_j$ and a free split pair. Let $d=d_j,w=\sec d,t=(1+w)/2$.
Three places remain beyond these five rays and the costs of §78.

**Theorem 88.1.** Apart from the large interval, one of the
following is necessary.

* At a double, one original member has its mate, and there
  is a free pair on the other side.
* There is a paid spacing, and both lines of one residue in
  that closed spacing carry free pairs, one making the payment.

In either case $9/5<w\le3$, $H_{M_j}\in[1/2,1]$ and
$H_{M_i}<1/3$ for $i\ne j$. The large interval contributes
no blocking contacts to the middle windows.

## The large interval

An additional free pair at a different middle member could
make another split. We check that the two pairs already
identified at $j$ still cannot stop a middle window in its
presence. At $x=0$ the free pair can be disabled unless
its pole is paired. By §87 the only pairing we need to consider
is with the pole of $M_j$ itself. A further cut within $j$ at a
different residue cannot then help at $x=0$, since a new pole
there has no survivor contact or partner and can be selected.
If the three places go to that new pole and pair, the
all-middle choice already works. There is no need for the
estimates below in this case.

With no new interior line in $j$, put
$V=5t^2/4$. Then $T\le V$, since the two split factors in
$j$ contribute at most $t^2$, and a single further cut can
increase this by at most $(1+\csc d)/2<5/4$ using $d>\pi/4$.
Thus $1\le T H_{M_j}^2\le V(t-1)$ gives $t>11/8$.
Also $w<3$. Indeed if $w\ge3$, the pinned ratio of §81
for $M_j$ is at most $V/w^2\le5/9$, retaining the factors of
all unsplit copies. Thus $H_{M_j}^2\le5/9$. But the end-height
ratio is at most $V/w$, giving as in §87
$$
 H_{M_j}^2\ge\frac{w(w-1)}{2V}\ge3/5 .
$$
For the two paired split lines the argument of §84 now applies.
A blocker in an adjacent target's window requires
$$
 4\tan d\tan s<5t/4,\qquad \tan s\ge\tan d/(1+V)
$$
for $s=a_j$ or $b_j$. This would give
$16(t-1)<(5/4)(1+5t^2/4)$, impossible for $11/8<t<2$.
When $M_j$ is in the five choices we simply select the pole
of the free pair and $M_j$ itself.

## Spending three places

Use the unpaired pole decisions of §82. The following account
includes the case of no further split in $J$.

1. A single mate at a double cannot interfere. If both originals
   have mates the tests of §85 apply. A free pair on just one
   side can only block one window, by selecting its pole unless
   its original is chosen. Thus at a double the only case to
   keep is a free pair and an opposite mate.
2. At a paid spacing a second free pair on the occupied pole
   can again obstruct at most one window. A perpendicular
   partner requires a new pole and two extras. A payment
   at an endpoint already uses the only line there with a
   survivor, and in the interior neither line has one.
3. A new unpaired pole with just the mate of an original can
   always be settled. A free pair on a line without an original
   or perpendicular pole is disabled. A second free pair on
   the untranslated line of the large interval does not affect
   the all-middle choice, which selects its pole. If the two
   previously identified splits were on the middle copy at
   different residues, the same decision disables the pair
   away from $M_j$.
4. The remaining possibility is a free pair at a middle
   member, numbered $M_0$. As in §86 its positive ray must
   contact both $M_2,M_3$, so $k=2,D=3$ and we can reflect
   to take $M_0\perp L_1$ and $M_1\perp L_2$. When $j\ne0$,
   replace $M_0$ by $R_0$ as in §86. This still selects $M_j$,
   so we can disable the free pair at $j$ as well as the
   one at 0. For $j=0$, if the pole of $M_0$ is unpaired,
   the same replacement works. Otherwise apply the switch
   in window 3 at the end of §86. The pair containing $M_0$
   is already met, so after switching the new free pair
   its mate must contact $L_4$, giving the all-middle
   colouring. A possible spare survivor mate at a double
   or payment pole can always be settled in these tests.

In the two surviving allocations there are no more cuts
inside the five intervals. Hence the two splits must be on
opposite copies at $j$. The original bounds of §§83–84
hold, as claimed.
