# Two mates at a double cannot cover the deficit

**Theorem 84.1.** With five short bases as in
[§78](five-short-bases.md), $E\ge8$. In particular
$(D,k)=(2,2)$ is impossible and $(3,2)$ requires $n=30$.

Suppose $E=7$. Use the allocation of [§83](one-middle-cut.md)
and number the double with the two mates
$u=R_0,\ v=L_1$, so $\delta_0=0$. Write their mates as
$\bar u,\bar v$. Reserve $j$ for the large interval of §83.
We have
$$
 d_j>3\pi/10,\quad
 1/2\le H_{M_j}\le1,\quad
 H_{M_i}<1/3\quad(i\ne j).
$$
Indeed $9/5<\sec d_j\le3$ and $\sin d_i<\cos d_j<5/9$
for $i\ne j$, so $H_{M_i}^2<(9/\sqrt{56}-1)/2<1/9$.

## The middle windows

Use $M_i$ with its middle window
$W_i=(M_{i-2},R_{i-1},L_{i+1},M_{i+2})$ from
[§82](seven-interior.md). At least $k\ge2$ targets lack
an original contact. The payment pairs cannot block these
tests by §82. Neither can the split pairs, as follows.

If their poles are unpaired we can select the pole of the
untranslated split, and the other unless $M_j$ is already
selected. If paired, settle them the same way whenever $M_j$
is selected. Otherwise $i=j\pm1$. Select the pole whose line
meets the quadrant $Q$ of the window and take the alternative
in $Q$ at the other pole. This is consistent even when it
is the mate of $M_j$. An oriented original $M_j$ cannot be
in $Q$ since it is absent from the window.

For such an adjacent $i$, let $B$ be the arc length between
the middle classes on their adjacent step, e.g.
$B=b_j+\delta_j+a_i$ for $i=j+1$. The absolute horizontal
dot product with $M_i$ on the two split lines is $\sin B$
or $\cos B$. Each is at least $\sin(s+\theta)$ for the
corresponding portions $s$ of $d_j$ and $\theta$ of $d_i$
on the arc or its complement. Both split pairs belong to
$J$. The contact estimate in [§81](both-copies.md) would
therefore give $4\tan d_j\tan s<t$ and hence $t<6/5$,
since $t=(1+\sec d_j)/2\le2$ and
$\tan s\ge\tan d_j/(1+T)$. This contradicts §83.

Thus only $\bar u,\bar v$ can cover missing original contacts.
Use the pole of the double whose line meets $Q$ and choose
the active alternative in $Q$. Window 0 contains $v$ and
window 1 contains $u$, so these two targets need original
contacts. The remaining possibilities are

| target without an original contact | required mate contacts |
|---|---|
| $M_2$ | $\bar v$ |
| $M_3$ | both $\bar u$ and $\bar v$ |
| $M_4$ | $\bar u$ |

Indeed $u,v$ have angular indices $8,12$, and $M_2,M_3,M_4$
have indices $13,10,7$. The directions of $M_2,u$ and of
$M_4,v$ are obtuse, excluding the other mate in those rows.
Window 3 has indices $1,2,3,4$ strictly between the negatives
of $u,v$. The separation by eight angular steps is strictly
more than $\pi$ because there are no triple classes.
Perturbing this quadrant both ways requires both contacts.

## Why the central target must be missing

Put the horizontal angles of $u,v$ at $0,\pi/2$. The angles
of $M_4,M_3,M_2$ are respectively $-\beta,\gamma,\pi/2+\alpha$,
where
$$
 \beta=b_4+\delta_4+d_0,\qquad
 \gamma=d_1+\delta_1+d_2+\delta_2+a_3,\qquad
 \alpha=d_1+\delta_1+a_2.
$$
These follow by adding the slot turns of §78.

If $\bar u$ contacts $M_4$, then $u$ cannot contact $M_1$.
Otherwise multiplication gives
$H_{M_4}H_{M_1}=\cos\beta\cos a_1$. But the left side is
less than $\sqrt{\sin a_4\sin b_1}$ by §82, while the right
side is at least $\cos(\beta+a_1)>\max(\sin a_4,\sin b_1)$.
By reflection, a contact of $\bar v$ with $M_2$ excludes a
contact of $v$ with $M_0$.

If only the two side targets were missing, both of these
exclusions would hold. Then the double contributes no original
window contact, so at least $k+1\ge3$ targets are missing.
Thus the central target $M_3$ must be missing, along with
at least one side target. The forced equalities are
$$
 H_{M_3}=H_u\cos\gamma=H_v\sin\gamma,\qquad
 H_{M_4}=H_u\cos\beta\ \text{if 4 is missing},\qquad
 H_{M_2}=H_v\cos\alpha\ \text{if 2 is missing}.
$$

## Where could the large interval lie?

* For $j=0$, $H_u\ge1/\sqrt T\ge1/2$ and
  $\gamma<\pi/5$. This gives $H_{M_3}>1/3$. Reflection
  excludes $j=1$ as well.
* For $j=3$ both $H_u,H_v$ are at least $1/2$, while both
  $\beta,\alpha$ are below $\pi/5$. Either missing side
  gives a second middle height above $1/3$.
* For $j=2$ we have $\gamma>3\pi/10$, giving
  $H_v<1/(3\cos(\pi/5))<1/2$. Thus 2 cannot be missing.
  The missing side 4 excludes the original contact of $u$
  with $M_1$. Nor can $v$ contact $M_0$, since
  $H_v H_{M_0}<1/6$ whereas $\cos b_0>\cos(\pi/5)$.
  Again the double supplies no original contact, requiring
  all three targets missing. Reflection excludes $j=4$.

This proves the theorem.
