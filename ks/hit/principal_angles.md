# A bound for any number of crossings

Let $U,V,E,F$ be orthogonal projections, with $EU=FV=0$. Let
$Z\succeq0$ be supported on a subspace orthogonal to both $U,V$.
Suppose
$$
 O=U+V+Z-E-F\succeq0.
$$
Write $c_i\in(0,1)$ for the nontrivial principal cosines of $U,V$,
with multiplicities. Set $m=\dim(\operatorname{ran}U\cap\operatorname{ran}V)$,
$n=\#\{i\}$ and $s=\sum_i c_i^2=\operatorname{tr}(UV)-m$.

**Proposition.** The quantity
$Q=\operatorname{tr} E(I-V)+\operatorname{tr} F(I-U)$ satisfies
$$
 Q\le\operatorname{tr} Z+\sum_i c_i^2\min(1/3,1-c_i)
   \le\operatorname{tr} Z+\min(s/3,4n/27).
$$
In particular this does not require the eigenvalues of $Z$ to be
bounded below.

## Two coordinate lists

Put $N=U+V$ and let $P$ project onto the support of $Z$.
All the operators vanish off the sum of the supports of $N,Z$.
On the common range of $U,V$, both $E,F$ vanish. Remove that range.
On each nontrivial principal plane choose unit principal vectors
$u_i,v_i$ in $U,V$ with inner product $c_i$. Define
$$
 a_i=(v_i-c_i u_i)/\sqrt{1-c_i^2},\qquad
 b_i=(u_i-c_i v_i)/\sqrt{1-c_i^2}.
$$
Include an orthonormal basis of $V\cap U^\perp$ in the first
list, and one of $U\cap V^\perp$ in the second, assigning each of
these extra coordinates $c_i=0$. Each list is orthonormal and their
concatenation $K$ is invertible onto the remaining support of $N$.

Use these coordinates together with the original coordinates on $P$.
Transform operators by congruence with $K^{-1}\oplus I$. The transformed
$N$ on the first two lists is $D$, with two-dimensional blocks
$$
 D_i=\frac1{1-c_i^2}
 \begin{pmatrix}1+c_i^2&2c_i\\2c_i&1+c_i^2\end{pmatrix}
$$
and scalar entries one on the extra coordinates. By $EU=FV=0$ the
transformed $E,F$ use respectively the first and second list, together
with $P$. Since either single list together with $P$ is orthonormal,
these individual matrices are still projections. Thus the transformed
$O$ has the form
$$
 \begin{pmatrix}D-T&-X\\-X^*&POP\end{pmatrix}\succeq0,
 \quad T=\operatorname{diag}(T_1,T_2),\quad
 X=\binom{X_1}{X_2},\quad X_jX_j^*=T_j-T_j^2.
$$

Put $r_i=(1-c_i)/(1+c_i)$, $h_i=(1-c_i^2)/(1+c_i^2)$
on both lists, with corresponding diagonal matrices $R,H$.
The eigenvalues of $D_i$ are $r_i,r_i^{-1}$. In particular
$D\preceq R^{-1}$ and $T\preceq H$. For the latter, use
$D\succeq\operatorname{diag}(T_1,0)$ and take the Schur complement
over the second list, obtaining the diagonal upper bound $h_i$.
The other list works identically. Also the two diagonal entries of $T$
on each principal plane sum to at most $2r_i$, by testing $D-T$
on the unit difference vector.

## A trace inequality

Increasing $D-T$ to $R^{-1}$ in the positive block matrix and taking
a Schur complement gives
$$
 \operatorname{tr}(POP)\ge\operatorname{tr}(X^*RX)
   =\operatorname{tr}R(T-T^2)\ge\operatorname{tr}R(I-H)T .
$$
For the last inequality, $T\preceq H$ gives $TH^{-1}T\preceq T$.
Thus
$$
 \operatorname{tr}(RHT)\ge
 \sum_{i,j}\frac{r_i h_i}{h_j}|T_{ij}|^2
 \ge\sum_{i,j}r_i|T_{ij}|^2=\operatorname{tr}(RT^2).
$$
The second step pairs $ij$ and $ji$, since
$(h_i-h_j)(r_ih_i-r_jh_j)\ge0$ by monotonicity.

The compression of $I-V$ to the first list has diagonal $c_i^2$
and all off-diagonal entries zero, and similarly for $I-U$ on
the second. Therefore
$$
 Q-\operatorname{tr}Z
 =\sum_i c_i^2 T_{ii}-\operatorname{tr}(POP)
 \le\sum_{\text{planes }i}c_i^2
 \left[2r_i\left(1-\frac{2r_i}{1+c_i^2}\right)\right]_+ .
$$
Here the first sum uses both lists while the final sum counts each
principal plane once. Write $c=c_i$, $r=r_i$. The bracket is at most
$2r(1-r)=4c(1-c)/(1+c)^2\le1-c$. It is also at most $1/3$.
Indeed substitute $c=(1-r)/(1+r)$ and use
$$
 6r^4+6r^3+7r^2-6r+1
 =6(r^2+r/2-1/5)^2+79r^2/10-24r/5+19/25>0.
$$
This proves the claim since $c^2(1-c)\le4/27$.

## Alternative end of the three-crossing argument

Continue [the three-crossing argument](threecross.md) at (1), after
proving every double component of each crossing is nonzero. The
crossings are independent, since $G=C^*EC+\operatorname{diag}
(\|D_i^A z_i\|^2)$ is positive definite. Therefore
$t_A+t_B-m\le7$ and $n\le3$. The proposition gives
$$
 Q\le 3+\min(s/3,4n/27).
$$
In the lower bounds of that argument write $c=\operatorname{tr}(UV)=m+s$.
For $(e_A,e_B)=(2,2)$ we obtain $Q\ge3+(2+2s)/9$.
This contradicts the upper bound $3+s/3$ for $s\le1$ and
$3+4/9$ for $s>1$. For $(2,3)$ we get
$Q\ge3+(1+4s)/9>3+s/3$.
For $(2,4)$, if $t_A\le4$ then $Q\ge6-3/9-2>3+4/9$.
If $t_A=5$ then $n\le2$, so
$$
 3+5/18+s/9\le Q\le 3+\min(s/3,8/27),
$$
impossible by separating $s\le1$ and $s>1$.
All other cases in the three-crossing argument already give
$Q>3+4/9$. This proves the exclusion without any numerical bound on
the overlaps between the three crossing rays.
