# Excluding exactly three crossing vertices

Continue the [argument for two or fewer crossings](crossings.md)
in dimension ten. We now show that **at least four crossings**
are necessary. Let $U=T_A,V=T_B,E=E_A,F=E_B$. Write $Z$ for the sum of
projections of the crossings, and $P$ for the projection onto their
span. Recall the bounds
$$
 \operatorname{rank}(PE)\ge2,\qquad \operatorname{rank}(PF)\ge2 .
$$
We use $E\perp U$, $F\perp V$, $P\perp U,V$, and the identity
$$
 O=U+V+Z-E-F\succeq0 .
$$
Suppose there are exactly three crossings.

## The three crossings form a triangle

The form $Z-P$ is nonnegative on $\operatorname{ran}(PE)$.
Indeed for $u\in\operatorname{ran}E$ put $w=Pu$ and $a=u-w$.
Then
$$
 0\le\langle u,Ou\rangle
 =\langle w,(Z-P)w\rangle-\|(I-V)a\|^2-\|Fu\|^2 .
$$
Likewise it is nonnegative on $\operatorname{ran}(PF)$.
We claim that $Z$ has at least two eigenvalues above one. Otherwise
each of these two image spaces contains a nonzero vector in the
eigenspace of eigenvalue one. This follows by intersecting with the
orthogonal complement of the space for eigenvalues above one.
If that upper space has dimension one, the eigenspace at one has
dimension at most one since $\operatorname{tr}Z=3$. If the upper
space is empty, $Z=P$ and the two image spaces intersect nontrivially.
Thus a unit vector $w$ in the eigenspace at one lies in both images.

Lift it to $u=w+a\in\operatorname{ran}E$ and
$v=w+b\in\operatorname{ran}F$ with $a,b\perp P$. Equality above gives
$u\perp F$ and by symmetry $b\in\operatorname{ran}U$. But then
$0=\langle u,v\rangle=\langle u,w\rangle=1$, a contradiction.

Let $C$ have unit columns $z_1,z_2,z_3$ on the crossings.
The Gram matrix $G=C^*C=I+H$ has the same nonzero spectrum as $Z$.
Thus $H$ has two positive and one negative eigenvalue, so
$$
 2\operatorname{Re}(g_{12}g_{23}g_{31})=\det H<0 .
$$
In particular the crossings pairwise contact. Their labels are
disjoint and each has a label on each side. They therefore carry
exactly one label on each side. Number the labels within both
triples so that $z_i$ carries label $i$ on each.

## Controlling the least Gram eigenvalue

Write $D_i^A,D_i^B$ for the two within-triple double projections
missing label $i$. Since $z_i$ belongs to the $i$th singleton
group of each side, we have
$$
 z_i=Ez_i+D_i^A z_i=Fz_i+D_i^B z_i.
$$
Both $C^*EC$ and $C^*FC$ have the same off-diagonal entries as $G$,
by orthogonality of the different double groups.

In fact every $D_i^A z_i,D_i^B z_i$ is nonzero.
For instance if $Ez_i=z_i$ then
$0\le\langle z_i,Oz_i\rangle$ gives
$\|Fz_i\|^2\le |g_{ij}|^2+|g_{ik}|^2$ for the other two indices.
But the squared length of the projection of $Fz_i$ onto the span
of $Fz_j,Fz_k$ is at least
$$
 \frac{|g_{ij}|^2+|g_{ik}|^2-2\operatorname{Re}(g_{ij}g_{jk}g_{ki})}
 {1-|g_{jk}|^2}
 > |g_{ij}|^2+|g_{ik}|^2.
$$
Indeed $Fz_j,Fz_k$ are independent, as dependence would make the
cyclic product real nonnegative. Their Gram matrix is bounded above
by that with both diagonals replaced by one, so its inverse is
bounded below by the inverse of that larger matrix. This proves
the assertion on both sides. In particular
$$
 e_A+t_A\le7,\qquad e_B+t_B\le7 .                         \tag{1}
$$

Put $D_i=\|D_i^A z_i\|^2+\|D_i^B z_i\|^2$ and $a_i=1-D_i$. Then
$$
 C^*(E+F)C=2G-\operatorname{diag}(D_i)\succeq0,\qquad
 C^*OC=H^2-\operatorname{diag}(a_i)\succeq0 .
$$
The [two-missing-row bound](../pair_labels.md) gives
$|g_{ij}|^2\le r=49/169$ for $i\ne j$.
Set $s_i=|g_{ij}|^2+|g_{ik}|^2$. The diagonal entries
$d_i=s_i-a_i$ of the second matrix satisfy
$d_i\ge0$ and $d_i d_j\ge|g_{ik}g_{jk}|^2$. Hence
$$
 a_i\le2r,\qquad
 a_i+a_j\le2|g_{ij}|^2+(|g_{ik}|-|g_{jk}|)^2\le3r.
$$
If the least eigenvalue $\lambda$ of $G$ were below $4/15$, a
unit eigenvector with squared coordinates $p_i$ would satisfy
$(1-\lambda)^2p_i\le s_i(1-p_i)$ by Cauchy–Schwarz. In particular
$p_i\le3/5$ for all $i$. Weighting the largest $a_i$ by at most
$3/5$ and bounding the remainder by the second largest gives
$\sum_i p_i a_i\le 8r/5$. The first positive matrix now gives
$$
 2\lambda\ge\sum_i p_i D_i\ge 1-8r/5>8/15,
$$
a contradiction. Thus $Z$ has rank three and each positive eigenvalue
is at least $4/15$.

## An inverse bound

Write $M=U+V+Z$ and use a superscript $+$ for the inverse on the
support, extended by zero. Since $E\preceq M$, every
$u\in\operatorname{ran}E$ belongs to the support of $M$ and
$\langle u,M^+ u\rangle\le\|u\|^2$. Indeed
$(M^+)^{1/2} E (M^+)^{1/2}\preceq I$ implies $E M^+ E\preceq E$.
With $u=w+a$ as above and $N=U+V$, we have $a\perp U$ and $a$ in
the support of $N$. Put $b=(I-N)a=(I-V)a$. This vector is also in
the support of $N$, and $b\perp V$, so $\langle b,Nb\rangle\le\|b\|^2$.
The scalar inequality $1/x\ge2-x$ on the positive spectrum gives
$\langle b,N^+b\rangle\ge\|b\|^2$. Thus
$$
 \langle a,N^+a\rangle
 =\langle a,(2I-N)a\rangle+\langle b,N^+b\rangle
 \ge\|a\|^2+2\|(I-V)a\|^2.
$$
Combining with the upper bound on $M^+$ gives
$$
 \langle u,(I-V)u\rangle
 =\|w\|^2+\|(I-V)a\|^2
 \le\tfrac12\langle w,(3P-Z^+)w\rangle .
$$

Put $q_A=\operatorname{tr}(EV)$ and $q_B=\operatorname{tr}(FU)$.
Sum over an orthonormal basis of $E$ and use the analogous inequality
for $F$. Since $0\preceq P(E+F)P\preceq Z$, we obtain
$$
 Q=e_A+e_B-q_A-q_B
 \le\tfrac12\operatorname{tr}\big(P(E+F)P(3P-Z^+)\big)
 \le\tfrac12\sum_{\lambda>0}(3\lambda-1)_+
 \le\frac{31}{10}.                                        \tag{2}
$$
The sum runs over the positive eigenvalues of $Z$. Their sum is
three. Only the smallest can contribute a negative value before
taking the positive part, and that value is at least $-1/5$.

## Lower bounds from the residual dimensions

Let $c=\operatorname{tr}(UV)$. The dimension of the intersection of
$U,V$ is at most $c$. Since their span is perpendicular to $P$,
$$
 t_A+t_B-c\le7.                                            \tag{3}
$$
By (1) both residual dimensions lie in $\{2,3,4,5,6\}$.
The [plane bound](plane.md) and [three-space bound](sign3.md)
give $q_A\le(t_B-c)/9$ for $e_A=2$, and
$q_A\le(t_B-c)/3$ for $e_A=3$.

For $e_A=4,5$ we have $q_A\le t_B/2$, and for $e_A=6$ we have
$q_A\le 3t_B/5$. Indeed apply the [three-factor trace argument](disjoint.md)
to each actual vertex $y$ in $T_B$. The argument applies even with
crossings, since a vertex of a singleton group in $A$ seeing $y$ carries no
$B$ label. The final estimate for the vanishing trace is bounded below
by $5p/4-(2+\lfloor e_A/2\rfloor)/8$, using the negative eigenvalue
count in dimension $e_A$. If $\|Ey\|^2\ge1/2$, then
$\sum x_i\le1$ and $p\ge(3/4)^3$, a contradiction in dimensions
four and five. If $\|Ey\|^2\ge3/5$ then $\sum x_i\le2/3$ and
$p\ge(9/11)^3$, a contradiction also in dimension six.

Interchange the sides so that $e_A\le e_B$. For $e_A=e_B=2$,
(3) gives $Q\ge4-7/9$. For $(e_A,e_B)=(2,3)$ it gives
$$
 q_A+q_B\le(t_A+t_B-c)/9+2t_A/9\le17/9,
 \qquad Q\ge28/9 .
$$
For $(2,4)$ we similarly get $q_A+q_B\le7/9+7t_A/18\le49/18$.
For $(2,5)$ or $(2,6)$ we can use $q_A\le2/9$ and $q_B\le3$.
For $(3,3)$ we get $Q\ge6-7/3$. For $e_A=3,e_B\ge4$ we have
$q_A\le1$ and $q_B\le12/5$. For $e_A,e_B\ge4$ we have
$q_A,q_B\le9/5$. In every case $Q>31/10$, contradicting (2).
