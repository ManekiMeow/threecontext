# A single double cannot cover two missing tests by itself

The window obstruction in [§84](double-mates.md) admits a
version **without** the large angle, the winding bounds or the
value of $E$. Retain the angular notation there.

**Theorem 85.1.** With five short bases and $k\ge2$, it is
impossible that a single double with both members paired
supplies all the missing original contacts in the middle
windows. Here the required cover is the table of §84, so if
the central target is missing both mates must hit it.

## A central contact consumes the whole double

At least two targets are missing. The argument of §84 up to
the central contact equations applies verbatim. In particular
$H_{M_3}=H_u\cos\gamma=H_v\sin\gamma$.

If $v$ contacted $M_0$ we would have
$$
 H_u H_v=\frac{\cos d_0\cos b_0}{\sin a_0}
 \ge\cot d_0,
$$
since $H_{M_0}=H_u\sin a_0/\cos d_0$ and
$\sin a_0\le\sin d_0\cos b_0$. But
$a_3<\gamma$ and $b_3<\pi/2-\gamma-d_0$. Hence
$$
 H_{M_3}^2=\frac{\sin a_3\sin b_3}{\cos d_3}
 <\frac{\sin\gamma\cos(\gamma+d_0)}{\sin d_0}
 <\sin\gamma\cos\gamma\cot d_0 ,
$$
contrary to the central equations. Reflection excludes a contact
of $u$ with $M_1$. Thus at least $k+1$ targets are missing,
forcing $k=2$ and the entire table of §84.

## Each side would need more than half a quadrant

Targets 0 and 1 must have original contacts, so $M_0\perp R_4$
and $M_1\perp L_2$. On the latter side
$$
 H_{M_1}=H_v\sin b_1/\cos d_1,\qquad
 H_{M_2}=H_v\cos\alpha .
$$
Equating their ratio to the ratio of the two contacts at
$L_2$ yields
$$
 \sin a_2\sin b_1=\cos d_1\cos\alpha\cos(b_1+\delta_1).
$$
Since $\alpha=d_1+\delta_1+a_2$, for $\alpha\le\pi/4$ the
left side is at most $\sin^2(\pi/8)$ and the right side is at
least $\cos^3(\pi/4)$, impossible. Thus $\alpha>\pi/4$,
and reflection gives $\beta>\pi/4$. But $\alpha+\beta<\pi/2$.

In particular, whenever the other pairs can be settled without
blocking the middle tests for either limiting quadrant, no
single double with two survivor mates suffices. This also gives
an alternative ending to §84.
