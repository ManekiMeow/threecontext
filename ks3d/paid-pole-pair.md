# The perpendicular poles at a paid spacing

**Proposition 89.1.** The second allocation of
[§88](eight-spares.md) is impossible. At $E=8$ both sides
of a paid spacing cannot supply the remaining free pairs.

In this case $5-D-k>0$ forces $D=1,k=3$ by §84. Take
$\delta=\delta_0$ as the paid spacing. After reflection, the
contact paying for it is between an extra $y$ and $L_1$.
Indeed with one residue between the endpoints there must
be an original at one end of the offending edge. Two rays
at the new residue have projected directions at multiples of
a right angle, so cannot be the offending edge in the short
arc. Measure $y$ from $R_0$ by $0\le\sigma<\delta$ and take
its direction as zero. Let $z$ be the extra at angle $\pi/2$.
Use bars for their mates and $Y,Z$ for their heights.

## Three forced targets

Use the middle windows as in §84. The other poles are settled
by §88. The angles of $M_4,M_3,M_2$ relative to $y$ are
$-\beta,\gamma,\pi/2+\alpha$, where
$$
 \beta=b_4+\delta_4+d_0+\sigma,\qquad
 \gamma=\delta-\sigma+d_1+\delta_1+d_2+\delta_2+a_3,
 \qquad \alpha=\delta-\sigma+d_1+\delta_1+a_2.
$$
Those of $M_0,M_1$ are $-\pi/2-b_0-\sigma$ and
$\pi+\delta-\sigma+a_1$.

The windows at $1,2,4,0$ contain respectively the directions of
$y,\bar z,\bar y,z$. This follows already from the two middle
members at each end of the window. The window at 3 is strictly
between $\bar y$ and $\bar z$, so either choice can be tested.
Whenever $\sigma=0$, these choices still respect any occurrence
on a split line.

Target 1 cannot be blocked by $y$, already perpendicular to
$L_1$. Thus $M_1\perp L_2$, requiring the only double at
$\delta_1=0$. All three direct contacts are at $2,3,4$.
Consequently $2,3,4$ all lack original window contacts and
$$
 H_{M_2}=Z\cos\alpha,\quad
 H_{M_3}=Y\cos\gamma=Z\sin\gamma,\quad
 H_{M_4}=Y\cos\beta.
$$
Now $z$ cannot block 0, since that would give
$H_{M_0}H_{M_2}=\cos(b_0+\sigma)\cos\alpha$.
The right side exceeds $\sqrt{\sin a_0\sin b_2}$ by adding
the two angles, contradicting §82. Thus $M_0\perp L_1$.
In particular
$$
 H_{M_0}>H_{M_1}>H_{M_2}
$$
by comparing the two contacts at $L_1$ and then at $L_2$.

## Returning to all middle members

Recall $d_j>3\pi/10$ and $H_{M_j}\ge1/2$, with all other
middle heights below $1/3$. Thus $j\ne1,2$. If $j=3$ then
$Y\ge1/2$ and $\beta<\pi/5$, forcing $H_{M_4}>1/3$.
If $j=4$ then $Y\ge1/2$ and $\gamma<\pi/5$, forcing
$H_{M_3}>1/3$. Hence $j=0$.

Take all five middle members and activate the pair of $y$,
choosing $y$. The only possible conflicts are with $M_0,M_2$.
For $M_0$ a conflict would require
$$
 Y=\sin(b_0+\sigma)/H_{M_0}\ge H_{R_0}\ge1/2 ,
$$
whereas $Y=H_{M_3}/\cos\gamma<1/(3\cos(\pi/5))$.
For $M_2$ it would require $Y H_{M_2}=\sin\alpha$.
Using $Y=Z\tan\gamma$ gives
$$
 H_{M_2}^2=\sin\alpha\cos\alpha/\tan\gamma>\sin a_2 ,
$$
since $a_2<\alpha<\gamma<\pi/5$ and
$\cos(\pi/5)>\tan(\pi/5)$. But $d_2<\pi/5$ implies
$H_{M_2}^2=\sin a_2\sin b_2/\cos d_2<\sin a_2$.
The choice extends and proves the proposition.
