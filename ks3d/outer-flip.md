# Flipping an extra pair at equality

**Theorem 39.1.** In the five-triple case of [§38](outer-count.md)
at order at most 30 over the reals,

$$
e+J\ge1 .
$$

Thus either an opposite pair $L_i,R_i$ is perpendicular or some
negative spacing requires **both** of its endpoints to be replaced.
In the latter case $g\le3$. We retain the repeated order and the
inclusion-minimal family hypotheses of §§35–38.

## What equality in the count would require

Suppose $e=J=0$. Use the choices realizing $J=0$ and assign one
replacement per missing spacing as in §38. Then $N=B=1$, $h=0$,
$A=5$. In particular all $K_i<1$ and every pair of non-neighbouring
bases has a distance-seven zero. The bound

$$
10\le A+2(P-B)+N+2(4-g)=10
$$

is tight throughout. All four extra places are used. Each unassigned
extra must block both possible targets and the assigned negative
replacement must block its one available target. Each positive
spacing without a middle contact must supply both targets from one
same-type outer pair, by direct contact or lower replacements.
There is no duplication between any of these contributions.

A lower replacement cannot be a mate of a survivor, since $K_i<1$.
It therefore belongs to a pair of two extras. Its mate is higher
than the corresponding survivor. Hence $1\le P\le2$. Pick a positive
spacing, with the additional requirement when $P=2$ that its assigned
lower ray have an unassigned mate. This is possible since only one
negative charge exists. By rotating and reflecting take the spacing
to be 0 and the assigned lower ray $y$ to point as $R_0$. Its mate
$y'=1/y$ points as $L_0$. We use ray names also for heights.

**Only one endpoint is changed here.** When $P=2$ the only unassigned
ray is $y'$, which cannot replace $L_1$. When $P=1$ there are no
available nonnegative distance-six outer pairs by §37, since $B=1$.
So if an extra $w$ replaces $L_1$ it is unassigned and higher,
as it must block both its distance-six targets. If $y'$ is unassigned
too, both $y'$ and $w$ have to block $L_3$, impossible. Otherwise
$y'$ pays the negative charge at spacing 4, giving $y'=D_0L_0$.
Then $y>R_0/D_0$ since $K_0<1$, so $yw=X_0=R_0L_1/D_0$ contradicts
$w>L_1$.

Consequently $y=R_0/D_0$ and $yL_1=X_0$. Its mate is unassigned
even for $P=1$, since $y'=D_0L_0$ would now give $K_0=1$.
Writing $C_i=\cos(a_i+a_{i+1})$, its two targets give

$$
L_2=y C_0,\qquad L_3=y C_3 .
$$

## Flip the pair in the test for $L_2$

This target is at angular index 9. Its quadrant contains indices
$0,1,2,3$, namely $L_0,M_1,R_2,L_4$. The only conflict in the test
is $y'$ against $L_2$ by equality in the count. Replace $y'$ by $y$.
All obligations are still met, so $y$ must have a selected neighbour.

* It cannot contact any ray on its own projection line except $y'$.
  Contact with $M_1$ would give a strictly positive distance-seven
  product for $R_0,M_1$, excluded by Lemma 33.2. Contact with $R_2$
  is excluded by the contact with its basis mate $L_1$.
  Also $yL_4<R_0L_4=X_4$. The target $L_2$ already contacts $y'$
  and is outside the horizontal plane, so cannot contact $y$.
* There is no pair of two extra rays on a middle line by §37.
  The only possible selected extra there is the mate of $M_3$,
  in the missing direction of class 3. By the window calculation
  in §33 it would have to block both indices 9 and 11, duplicating 9.
* An extra pointing as $R_2$ must already contact $R_0$ if unassigned.
  If assigned it pays at spacing 2 and contacts $L_3$ (in the
  two-positive case only $y'$ is unassigned). This excludes contact
  with $R_4$ in that same basis. A negative replacement thus has to
  contact $R_0$. A lower replacement contacting $y$ would require
  $R_0R_2>C_0$, so this pair must provide both targets at spacing 0
  by tightness. In particular a lower replacement pointing as $R_2$
  has to contact $R_0$. In this case there is only one such ray,
  since the two extra pairs are on classes 0 and 2. In every case
  contact with $R_0$ precludes contact with $y$ of different height.

The only possibility is an extra $z$ pointing as $L_4$. It is higher
since $yz=X_4$. If unassigned it would have to block $L_2$, already
covered. Thus it pays the negative charge at spacing 3 and contacts
$R_3$. This excludes $L_2$ in the same basis, leaving $L_1$ as its
required target. We have proved

$$
yz=X_4,\qquad zL_1=C_4,\qquad yL_1=X_0 .
$$

## A comparison of three successive ratios

We use the following consequence of [§35](five-triples.md). If
$a_3\ge a_0$ and $Q_2<1$, then $a_2>a_1$. Indeed

$$
Q_2^2=\frac{X_1Y_2Y_3}{X_2Y_0Y_4}
$$

would otherwise be at least one by monotonicity of
$\sin t/\sin(t+a_0)$ and $Y_3\ge Y_4$. Hence $Y_2>Y_0$ and

$$
\frac{1}{(Q_1 Q_2 Q_3)^2}
=\frac{W_3}{W_0}
=\frac{X_3}{X_0}\frac{Y_0^2Y_4}{Y_2^2Y_3}
<\frac{X_3}{X_0},
$$

using $Q_i^2=W_{i-1}/W_i$ from the height formulas.

## One positive spacing

Write $D_0=d>1$. Then $D_3=1/d$ and $Q_1=Q_2=Q_3=d^{-2/5}$.
If $z$ is paired with $R_4$, then

$$
X_3=L_3R_4=y C_3/z,\qquad X_0=y C_4/z.
$$

Thus $a_3=a_0$ by strict monotonicity of
$\sin t/\cos(t+a_4)$. The comparison above gives $d^{12/5}<1$.

Otherwise the mate $1/z$ is unassigned. It must hit both $R_1$
and $R_2$, giving $R_1=z C_4$ and $R_2=z C_2$.
Now $Q_1=Q_2$ gives $C_2=yz C_0=X_4 C_0$, impossible since
$C_2=\sin(a_4+a_0+a_1)>X_4$.

## Two positive spacings

Both extra pairs are needed for lower replacements. Thus $1/z$ points
as $R_4$ and pays the second positive charge at spacing 4. It must
contact $L_0$, since using $y'$ instead gives product $1/X_4>1$.
Write $D_0=d>1$, $D_4=f>1$. We obtain

$$
L_0=X_4 z,\quad R_0=d X_4/z,\quad R_4=f/z,\quad
Q_1=Q_2=Q_3=z^{-2},\quad Q_0=d/z^2,\quad Q_4=fd/z^2.
$$

In particular $z^{10}=d^2 f$ by the product of the $Q_i$, so $z>1$.
One of spacings 0 and 4 must supply two outer targets. Its $L$ pair
cannot do so since $L_1$ and $L_3$ are already covered by $z$ and
$y'$ respectively. Neither lower replacement can cover either target
of its spacing's $R$ pair, since it contacts $L_1$ or $L_0$ respectively,
excluding $R_2$ or $R_1$ in that basis. Hence a direct $R$ contact is
required.

* $R_0R_2=C_0$ gives $d X_4^2=z^4$, whereas $K_0=d X_4^2<1$.
* $R_4R_1=C_4$ gives $f=z^4$. Now $X_3=L_3R_4$ gives
  $X_3/C_3=f X_0/C_4$, so $a_3>a_0$. The comparison above requires
  $z^{12}<X_3/X_0=f C_3/C_4<z^4$.

Both fail. This proves the theorem. The argument needs exact equality
in the ten-target count and does not exclude $e>0$ or $J>0$.
