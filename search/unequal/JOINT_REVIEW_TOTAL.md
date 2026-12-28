# Frame and trace inequalities on both total lists

[Optional matrices](review_joint_total.py) · [Direct checks](review_joint_total_control.py)

This uses the eight [incidence columns](JOINT_INCIDENCE.md#projected-incidence)
outside the root context. It complements the
[frame test on differences](JOINT_REVIEW_FRAME.md), which works on
individual neighbors in a single list. The argument applies over both
fields, for arbitrary dimension and positive probabilities. It uses
the [frame cap](SPECTRUM.md) and no additional degree restrictions.

## Eliminate the root component

Let $A,B,C$ denote the full context projections, $J=\psi\psi^*$ and
$A'=A-J$, with $B',C'$ defined similarly. Suppose
$20(A'+B'+C')\preceq H I$ with $H>20$. Here $H=41$ for $(10,10,11)$.
The summation map from the direct sum of the three reduced ranges
has its squared norm bounded by $H/20$, since composing this map
with its adjoint gives $A'+B'+C'$.

Take $u\in\operatorname{ran} B'$ and $v\in\operatorname{ran} C'$,
put $w=u+v$, and let $y\in\operatorname{ran} A'$. The frame bound gives

$$
0\le H(\|u\|^2+\|v\|^2+\|y\|^2)-20\|w+y\|^2.
$$

The minimum over $y$ is attained at $y=20A'w/(H-20)$, by completion
of the square. Multiply the minimum by $H-20$ to get

$$
(H-20)\big[H(\|u\|^2+\|v\|^2)-20\|w\|^2\big]-400\|A'w\|^2\ge0 .
$$

## The total-list columns

For $i\in A$ set $R=\sum_{j\in N_B(i)} f_j$ and
$R'=\sum_{j\in N_C(i)} f_j$ using the phased weighted events. Use

$$
X=(R,R',Bf_i,Cf_i,CR,BR',CBf_i,BCf_i).
$$

The corresponding containing contexts are
$D=(B,C,B,C,C,B,C,B)$. Form $u$ from any real linear combination of
the centered columns $(I-J)X_j$ with $D_j=B$, and similarly $v$ for
$D_j=C$. This gives one positive matrix of order eight after averaging
with the ordered degree indicator.

Use the incidence Grams $\mathcal T,\mathcal A,\mathcal P$ of $X,AX,JX$
in rows 1 through 8, all with scale 100 after taking real parts.
In particular $\mathcal P$ is the scalar Gram of
$(M,M',t,t,M,M',t,t)$, with $M=10\|R\|^2$, $M'=10\|R'\|^2$ and
$t=10p_i$. Then the matrix entries are

$$
(H-20)\big(H[D_j=D_k]-20\big)
  (\mathcal T_{jk}-\mathcal P_{jk})
-400(\mathcal A_{jk}-\mathcal P_{jk}).
$$

This couples the lists on both sides to their transfers and the projected
root. It requires no new coordinates. Exchanging $B,C$ swaps adjacent
columns in each of the four pairs. We use one representative for each
order and degree up to this exchange.

For one simple scalar check put $Y=R+2Bf_i$, $Z=R'+2Cf_i$. Use
$u=(I-J)(Y+2BZ)$ and $v=-(I-J)(Z+2CY)$. This tests the matrix on
$(1,-1,2,-2,-2,2,-4,4)$. The sum $w=(I-J)((I-2C)Y-(I-2B)Z)$
compares two reflections of the weighted lists after centering.

## Trace after projecting back to the root context

The [defect operator](JOINT_REVIEW_DEFECT.md)
$S=2(A+B+C)-3I-3J$ kills the state, and
$\operatorname{tr}(AS^2A)=a-9$. Thus

$$
\|ASx\|^2\le(a-9)\|(I-J)x\|^2
$$

for every vector $x$. Indeed $AS$ has squared Hilbert–Schmidt norm
$a-9$ and $ASJ=0$. Apply this to all combinations of
$(X_0,X_1,X_2,X_3,X_4)$, with $X_0=f_i$ and $X_1,\ldots,X_4$ as above.
These vectors need not belong to one context.
Compute the image of each column using

$$
ASX_0=A'(-X_0+2X_3+2X_4),\qquad
ASX_j=A'(X_j+2X_{j+4}),\quad 1\le j\le 4.
$$

For instance $X_1\in\operatorname{ran} B$ and $CX_1=X_5$.
Let $L$ be the five-by-nine array of coefficients on the right.
Using the full incidence matrices, including index zero, the test is

$$
(a-9)(\mathcal T-\mathcal P)[0{:}5,0{:}5]
 - L(\mathcal A-\mathcal P)L^\top\succeq 0 ,
$$

where the submatrix consists of indices zero through four.
The extremal case $a=9$ makes $AS=0$, so no division by $a-9$
is necessary.

## Reproduction

Call `review_joint_total.apply(s)` after `joint_incidence.apply(s)`.
Run `python3 -B -S review_joint_total_control.py`. The check constructs
each centered column $r$ directly, then places $20A'r$ in the root slot
and $(H-20)r$ in its containing slot. Take $H$ times the direct-sum
Gram minus 20 times the Gram of the sums and divide by $H-20$.
For the trace check apply the defining expression for $S$
to each input vector, then project onto $A$. Compare every resulting
entry with the assembler.

All 712 entries agree on the [formal complex example](review_joint.py).
Its form is indefinite and gives no PSD evidence. On H33 and its
two labelled refinements, 178, 534 and 1,157 entries agree, and all
4, 12 and 26 matrices respectively pass exact PSD tests with the generic
cap $H=60$. The test alone establishes no new exclusion.
