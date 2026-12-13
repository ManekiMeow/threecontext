# Exactly one neighbouring spacing must be positive

Assume [§42](seven-contacts.md) and label the unique opposite
contact $K_0=1$. A positive spacing means $D_i>1$.

**Theorem 43.1.** After reflection if necessary,

$$
D_0>1,\quad D_4\le1,\quad N=B=1,\quad J=0,\quad A=5.
$$

There must be direct contacts $R_2,M_3$ and one each from classes 2
and 3 of the distance-seven table. Every contribution in the
ten-target bound of §40 must attain its maximum with no repeated
target.

## Two losses are impossible

We have $A\ge2+N+2B+J\ge5$, counting the opposite contact twice.
So at least three of the four other classes must supply direct
contacts. By §42 each of $D_0\le1$ and $D_4\le1$ loses one of those
classes, respectively 1 and 4. Thus at least one spacing is positive.

## Two positive neighbours are impossible

Suppose $D_0,D_4>1$. By §41 these are the only positive spacings,
there is just one negative spacing, and all three missing contacts
use single replacements. The two lower replacements require two
pairs of extras. Hence the negative replacement is the mate of
one of them. It cannot be on class 0, whose directions can pay
only at 0 and 4. Reflect so the mate pair is on class 1, paying
at 0 and 1. Then

$$
K_1=D_0 D_1=D_0 X_0^2,\qquad D_1=X_0^2,\qquad
K_2=X_1^2/D_0<X_1^2 .
$$

Thus $t_2>1$ in §42 and class 2 supplies no contact. Now $A=5$
and the count

$$
10\le A+2(P-B)+N+2(4-g)=10
$$

is tight. Class 1 must supply $s_1=1$ since $t_1=1$ would cover
$L_0$ twice. In particular $R_2$ is covered by $M_3$.

Consider the target $R_3$. The distance-seven contact $s_2=1$
is excluded. Its distance-six positions are $R_1$ and $R_0$,
at spacings 1 and 3 respectively. Both have strictly negative
original products by §37 since $D_1<1$ and $D_3=1$. The higher
replacement at $R_1$ already contacts $L_2$ and cannot contact
its basis mate $R_3$. Thus the remaining extra must point as
$R_0$ to block $R_3$. But it must block both of its possible
targets, duplicating $R_2$. This contradiction excludes the case.

## The resulting equality

Take $D_0>1$ and $D_4\le1$. Class 4 supplies no contact since
$s_4>1$. So $5\ge A\ge2+N+2B+J\ge5$ and equality holds throughout
the bound in §40. Again $t_1=1$ would duplicate $L_0$, so $s_1=1$.
In particular

$$
X_0^2<K_1=X_1Y_1/T_2<Y_1^2,\qquad
Y_2=\frac{X_0 X_4 Y_0 Y_3}{Y_1}<X_4.
$$

The last formula uses $K_0=1$. The remaining gaps must satisfy
$a_0<a_1+a_2$ and $a_4>a_2+a_3$.
