# A strengthened reflection estimate

This lemma applies at the repeated rays in the [four-row](four.md)
and [five-row](five.md) arguments, in any dimension. Let the root
be $x$ and let $Q$ be the sum of projections on the intersection of
its two missing rows. Write $Q^+$ for the set of members of this
intersection in contact with $x$. Assume no transversal through $x$
meets both rows. Write $B$ for the sum of projections over contacts
of $x$ not in either missing row. Then $Bx=x+Qx$, by expanding
$x$ in the three other covers and subtracting the two row
resolutions, correcting for the double subtraction of $Qx$.
Assume $h<1$ in the notation below.

Use $c=|Q^+|$ for the number of common contacts, $h$ for their projection
probability on $x$, $w=(I-Q)x/\sqrt{1-h}$ for the normalized residual
and $b=\langle w,Bw\rangle$. Write $\alpha=2h/(1+h)$. Then
$$
 b\ \ge\ \frac{1-h}{1+h}-\frac{c-9h}{11(1-h)}
 +\frac{1+h}{1-h}\min_{0\le k\le c,\,k\in\mathbb Z}
 \frac{(k-3\alpha)^2}{11k+9}.                                      \tag{R}
$$
In particular $b\ge16/31$ when $c=3$ and $b>77/200$ when $c=4$.

For an omitted contact $o$ of $x$ put
$z_o=\langle o,x\rangle$, $v_o=\langle o,Qx\rangle$ and let $k_o$
count the $y\in Q^+$ seeing $o$. As $Bx=x+Qx$, we have
$\|z\|^2=1+h$, $\langle z,v\rangle=2h$ and
$\|z-v\|^2=(1-h)b$. Thus
$$
 \|v-\alpha z\|^2=(1-h)\left(b-\frac{1-h}{1+h}\right).
$$
For each $y\in Q^+$ the common neighbours of $x,y$ are orthogonal
omissions. For their span projection $T_y$,
$$
 \|(2T_y-I)x-3y\langle y,x\rangle\|^2=1-9|\langle y,x\rangle|^2.
$$
Project each residual onto those common neighbours and sum the
squared norms. For each fixed $o$, the corresponding $k_o$ scalar
residuals sum to $k_o z_o-3v_o$. Thus Cauchy–Schwarz gives
$$
 \sum_{o:k_o>0}\frac{|k_o z_o-3v_o|^2}{k_o}\le c-9h .
$$
Add $11\|v-\alpha z\|^2$ to both sides. By completing squares in
each $v_o$ the left hand side is at least
$$
 11\sum_o\frac{(k_o-3\alpha)^2}{11k_o+9}|z_o|^2 .
$$
For $k_o=0$ this holds because $v_o=0$. Rearranging gives (R).

If $c=3$ and $b<16/31$, then $h>15/47$ by $b\ge(1-h)/(1+h)$.
Hence $15/31<\alpha\le1/2$. The minimum in (R) is at $k=2$,
since $(17/31)^2/31<(14/31)^2/20$ and the cases $k=0,3$
have still larger lower bounds. Subtracting $16/31$ from the
right hand side of (R) now gives
$$
 \frac{4(3h-1)(81h-29)}{341(1-h^2)}\ge0,
$$
a contradiction.

If $c=4$ and $b\le77/200$, then $h\ge123/277>0.444$. Hence
$0.61<\alpha\le8/13$. The minimum is again at $k=2$ by direct
comparison. Since $h\le4/9$, (R) gives
$$
 b \ge \frac5{13}-\frac{0.004}{11(5/9)}
                 +\frac{5}{2}\frac{(2/13)^2}{31}>\frac{77}{200},
$$
a contradiction.

The same reflection estimate holds for every unit vector $x$
in a fixed root projection in a projective assignment when $h<1$.
Use $z_o=P_o x,\ v_o=P_oQx$, $P_yx$ instead of
$y\langle y,x\rangle$, and group contacts by nonzero products
with the entire root projection. The common-neighbour projections
satisfy $\langle x,T_yP_yx\rangle=2\|P_y x\|^2$. The vector-valued
Cauchy–Schwarz argument is unchanged.
