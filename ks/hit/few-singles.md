# Counting singly used neighbours of a triply used ray

In the [complementary-triple setting](oblique.md), let $s$ count all
retained singles at $y$, and let $q,p$ be the squared projection masses
on $E_A,T_A$ respectively. Then
$$
 \begin{array}{ll}
 s\le4 &\Longrightarrow q=0,\\
 s\le5 &\Longrightarrow 9q+p\le1,\\
 s\le6 &\Longrightarrow 4q+p\le1.
 \end{array}
$$
This is independent of dimension. Assume $q>0$ and use the three
families of projected active lines as in [the plane proof](plane.md).
Each spans $w$. At most one may consist of a single line, since then
the line is along $w$ and the remaining family must have a line seeing
$w$. Thus $s\ge5$. If any family contains $w$ as a line,
[the one-line estimate](oblique.md) gives $9q+p\le1$. This also
settles $s=5$.

Consider $s=6$ with no such line. Each family now consists of two
distinct lines in a plane spanned by $w$ and a unit vector $z_i\perp w$.
Call a line ordinary if it sees $w$, so it has a representative
$w+u$ with $u$ a nonzero multiple of $z_i$. Call the family mixed
if it has just one ordinary line. Its other line is then along $z_i$.

We use two bounds. Write $t_i=1+x_i$ as in the sign argument.
If every ordinary line of family $i$ has $\|u\|^2\ge L$, then
$$
 1\ge\langle z_i,C_i z_i\rangle\ge L\langle w,C_i w\rangle
 \ge L/t_i.
$$
If the family is mixed with $L=\|u\|^2$, then $x_i\ge4L$. Indeed
split $R_i y/\sqrt q$ along its two orthogonal active rays. Their
projections sum to $w$, so they are exactly $w+u,-u$ in the common
space. Their residuals have real inner product $L$, so their sum has
squared norm at least $4L$.

## Pairwise contacting residual directions

Suppose first every $z_i,z_j$ from different families are in contact.
Then every line has a neighbour in each other family, since the
transition between the two planes has rank two. No line can have both
neighbours in one other family, since a neighbour from the third would
complete a triangle with one of them. Thus each transition consists
of a perfect matching of contacts and a perfect matching of zeros.
There are no mixed families, since $z_i$ sees both lines of the other
family.

Choose one line from the first family and the lines orthogonal to it
in the other two. The latter must be orthogonal to one another, since
both see the other line of the first family. The unused three lines
are likewise orthogonal. Write the two triples as $w+u_i$ and
$w+\lambda_i u_i$. Then $\langle u_i,u_j\rangle=-1$ and
$\bar\lambda_i\lambda_j=1$ for every $i\ne j$, so all multipliers
have modulus one. Orthogonality in the first triple implies
$\sum_i 1/(1+\|u_i\|^2)\le1$ by projecting $w$. Consequently
$\sum_i t_i\ge\sum_i\|u_i\|^2\ge6$ by the arithmetic-harmonic
mean inequality.

## An orthogonal pair of residual directions

Suppose $z_1\perp z_2$. Every ordinary line in family 1 sees every
ordinary line in family 2. Thus each ordinary line of family 3 is
perpendicular to all ordinary lines in at least one of the first two
families. Such a family must be mixed since the ordinary lines of
an unmixed family span $w$.

If family 3 is mixed we have two mixed families with orthogonal
ordinary lines. For such lines $w+u,w+v$, $\|u\|\|v\|\ge1$, so
the two corresponding $x_i$ sum to at least eight. Otherwise the two
ordinary lines of family 3 cannot both be perpendicular to the same
ordinary line, since they span $w$. Hence families 1 and 2 are both
mixed. Let $L>0$ be the larger squared residual norm of their ordinary
lines. Each ordinary line of family 3 has squared residual norm at least
$1/L$. Therefore
$$
 x_1+x_2+x_3\ge 4L+1/L-1\ge3 .
$$
In every case $1-p=q(1+\sum x_i)\ge4q$, proving the last bound.

## A linear bound in every dimension

Let $h$ be the sum of squared overlaps with the doubly used rays.
With the analogous $p$ for triply used rays other than $y$, we have
$q=1-p-h$ by the decomposition $I=T_A+E_A+\sum_i D_i$.
No ray in contact with $y$ carries a label of $B$. We obtain
$$
 \boxed{\qquad s\ge20q=20(1-p-h).\qquad}
$$
In fact for $q>0$ we have $s>20q/(1-p)$. Suppose otherwise, and
write $u=\sum t_i/3$ and $v=1/u$, so $q/(1-p)=v/(3-2v)$.
The result for $s\le6$ follows from the preceding proof.

For $s\ge10$, the [sign argument](oblique.md) gives
$s\ge3v^2(1+2v)^2$. We would have $v\ge3/4$ and
$3v(1+2v)^2(3-2v)\le20$. This product is log-concave on
$[3/4,1]$ and both endpoint values exceed 20.

For $7\le s\le9$, write $n_i$ for the three counts of active
singleton rays in ascending order. No projected family contains the
line $w$ by the one-line bound. Thus $n_i\ge2$. Put
$r_i=\operatorname{tr}C_i$ and $z_i=\langle w,C_iw\rangle$.
Since $w$ lies in the range of $C_i$, we have
$r_i\le n_i-1+z_i$. Apply the sign bound in product form,
$$
 \prod_i\frac{1+2z_i}{t_i}
 \le\left(\prod_{i<j}\min(r_i,r_j)\right)^{1/2}.
$$
We can replace all $z_i$ by $1/t_i$ on the left and $r_i$ by
$R_i=n_i-1+1/t_i$ on the right. Indeed, first enlarge $r_i$ to
$n_i-1+z_i$. Then decreasing any $z_i$ can only decrease the ratio
of left to right, because at most two square-root factors decrease
and $(1+2z)/(n_i-1+z)$ is increasing. By convexity of
$\log((1+2/t)/t)$ the new left side is at least $((1+2/u)/u)^3$.

* For $s=8$ or $9$ with $n_1=2$ the new right side is at most
  $\sqrt{n_1^2 n_2}\le\sqrt{12}$. But $u\le3/2$, and
  $(14/9)^3>\sqrt{12}$.
* For $s=9$ with all $n_i=3$, bound the new right side by
  $\sqrt{\prod R_i}$. This would give $\prod f(t_i)\le1$ where
  $f(t)=(t+2)/(t^{3/2}\sqrt{2t+1})$. This decreasing function is
  log-convex by differentiation, and $f(38/27)>1$ whereas
  $u\le38/27$.
* For $s=7$ we have $(n_1,n_2,n_3)=(2,2,3)$ and $u\le34/21$.
  If $\max(t_1,t_2)\ge5/4$ the new right side is at most
  $(9/5)\sqrt2$, less than $((1+2/u)/u)^3$. Otherwise
  $t_1t_2t_3\le(5/4)^2(34/7-5/2)$ by balancing the first two
  variables and increasing them to $5/4$. Since $t_3\le20/7$,
  the new left side is at least
  $$(13/5)^2(17/10)/\big((5/4)^2(34/7-5/2)\big)>\sqrt8,$$
  again exceeding the new right side.
