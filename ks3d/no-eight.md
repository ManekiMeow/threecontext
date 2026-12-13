# Nine rays beyond the spacing payments

**Theorem 90.1.** In the real order with five survivors all
having gaps $4,4,7$, the budget of §80 satisfies $E\ge9$.
In a smallest real counterexample on at most 30 rays this
forces exactly three direct spacing contacts. There are
either two doubles and no payment, or one double and one
payment. The latter case requires $n=30$.

## The last allocation at eight

By [§88](eight-spares.md) and [§89](paid-pole-pair.md), we
only need the double with $u=R_0,v=L_1$, with an original
mate $\bar u$ on the first side and a free pair $z,\bar z$
on the other. Here $z$ points as $v$. Use $Z=H_z$ and the
angles $\alpha,\beta,\gamma$ of [§84](double-mates.md).

Recall $d_j>3\pi/10$, $H_{M_j}\in[1/2,1]$, and all other
middle heights are below $1/3$. An **original** window
contact of $M_i$ with $L_{i+1}$ implies $H_{M_i}>H_{M_{i+1}}$
by taking the ratio of their products with $H_{L_{i+1}}$.
Likewise for a contact with $R_{i-1}$.

At least two targets are missing original contacts. By §88,
using the same window choices and angles as in §§84 and 89
gives this table.

| missing target | necessary equation |
|---|---|
| 0 | $Z H_{M_0}=\cos b_0$ |
| 1 | impossible since $u$ is selected |
| 2 | $H_{M_2}=Z\cos\alpha$ |
| 3 | $H_{M_3}=H_u\cos\gamma=Z\sin\gamma$ |
| 4 | $H_{M_4}=H_u\cos\beta$ |

In addition, on the **all-middle** choice we may activate
the free pair. Each of its members must contact a middle
member. For $z$ this requires 0 or 4. It cannot contact
1 since $v$ already does, and the other two directions
are acute. For $\bar z$ it requires 2 or 3.

## Target 2 cannot be missing

If $\bar z$ contacts $M_2$, the calculation of §84 gives
$$
 ZH_{M_0}=\frac{H_{M_2}H_{M_0}}{\cos\alpha}<\cos b_0.
$$
Thus $z$ must contact $M_4$ and $ZH_{M_4}=\sin\beta$.
The original contact of 0 cannot be at $R_4$. Otherwise
$$
 ZH_{M_0}=\frac{\sin\beta\cos(a_0+\delta_4)}{\sin b_4}
 >\cos b_0.
$$
Indeed the difference after clearing the denominator is
$\sin(b_0+a_0+\delta_4)\cos(b_4+a_0+\delta_4)>0$.

Hence $M_0\perp v$ and $M_1\perp L_2$ since the contact
between bases 0 and 1 is taken. Now
$H_{M_0}>H_{M_1}>H_{M_2}$ and
$$
 H_{M_2}H_{M_4}=\sin\beta\cos\alpha .
$$
We cannot have $j=0$ because both factors on the right
would exceed $\cos(\pi/5)$, nor $j=1,2$ by the height order.
For $j=3,4$ we have $\alpha<\pi/5$ and
$$
 \frac{H_{M_2}}{H_{M_0}}
 =\frac{\sin a_1\sin a_2}{\cos b_0\cos(b_1+\delta_1)}
 \le\frac{\sin^2(\pi/10)}{\cos^2(\pi/5)}<1/5 .
$$
Thus $H_{M_2}<1/15$. For $j=4$ this is impossible since
$\sin\beta\ge\sin b_4\ge1/4$ by §88.

Finally if $j=3$, target 3 cannot be missing since
$Z=H_{M_2}/\cos\alpha<1/2$. Thus 4 is missing and
$H_{M_0}=H_{M_4}\sin a_0/(\cos d_0\cos\beta)$.
Substituting $H_{M_0}>H_{M_2}$ and the product above gives
$$
 H_{M_4}^2>\cos d_0\cos\beta\cos\alpha
$$
since $\beta>a_0$. But each cosine exceeds $\cos(\pi/5)$
whereas $H_{M_4}<1/3$. This excludes any contact of
$\bar z$ with $M_2$.

## The remaining targets

Thus $\bar z$ contacts $M_3$. If 3 is missing, then
$H_{M_3}=H_u\cos\gamma$ as well. The central calculation
of [§85](single-double.md) gives
$$
 H_{M_0}H_{M_3}=
 H_{M_3}^2\frac{\sin a_0}{\cos\gamma\cos d_0}
 <\cos b_0\sin\gamma .
$$
Thus 0 cannot be missing, and the second missing target
must be 4. Now $H_{M_4}=H_u\cos\beta$ excludes $j=4$
since then $\gamma<\pi/5$ would force $H_{M_3}>1/3$.
Also $j=0$ would give $H_u\ge1/2$ and the same contradiction.

The side contact at 4 rules out $u\perp M_1$ by §84, so
$M_1\perp L_2$ and $M_2\perp L_3$. Thus $j=1$ is the
only remaining possibility. But now 0 cannot contact $v$
since $H_v\le1$ and $\cos b_0>\cos(\pi/5)$. It contacts
$R_4$, forcing $\beta>\pi/4$ by §85, whereas $\beta<\pi/5$.

Therefore 3 has an original contact. Both 0 and 4 must be
missing, so $H_{M_0}H_{M_3}=\cos b_0\sin\gamma$.
Again 1 contacts $L_2$, then 2 contacts $L_3$ and 3 contacts
$L_4$. The height order forces $j=0$ or 1. For $j=1$ the
right side exceeds $\cos^2(\pi/5)$ and the left is below
$1/9$. For $j=0$ use $M_2\perp L_3$ to obtain
$$
 H_{M_2}=\frac{\cos b_0}{H_{M_0}}
 \frac{\sin\gamma\cos(b_2+\delta_2)}{\sin a_3}
 >\cos b_0\ge1/3 .
$$
Here $\gamma>b_2+\delta_2+a_3$, and
$\sin(B+a_3)\cos B>\sin a_3$ for $B=b_2+\delta_2$.
This final contradiction proves the theorem.
