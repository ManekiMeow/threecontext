# Signed mass passing through singleton lists

**Theorem.** Fix $x$ in a ten $A$ of a positive three-context GHZ
realization. The other sizes, field, dimension and probabilities are
arbitrary. Use any triangle-free extension. Write $X=p_x$. Consider
any nonempty collection of events of $C$ whose $B$ lists are
singletons missed by $x$. Group the collection by these singletons.
For each group let $c$ be the sum of its state-weighted vectors
and $w$ the weighted vector of its unique $B$ contact. Write
$$
y=\|c\|^2,\quad W=\|w\|^2,\quad Z=W-y,
\quad h=(f_x,c),\qquad H=\sum h
$$
using real parts of Hermitian products. Then $Z>0$ in every group and
$$
3(X-H)\ge\sum\left(\frac{(h-y)^2}{y}+\frac{h^2+y^2}{2Z}\right)
>\sum\frac{\max(h^2,y^2)}{W}. \tag{1}
$$

In particular the sum of products at $x$ from its $C$ neighbors
with **at least two onward contacts in $B$ is strictly positive**.
Indeed select all neighbors with singleton lists. When there are
none, the sum is $X$. This proves the
[singleton-cover exclusion](NO_SINGLETON_COVER.md) and strengthens
it to a quantitative inequality allowing signed or complex overlaps.

The selected events need not see $x$. **Their total probability is
less than $4X$**, since $3h+(h-y)^2/y=y+h+h^2/y\ge3y/4$.
For example, every row of a ten missing the target of a leaf has
probability above a quarter of the leaf probability. If it misses
the leaf as well, the lower bound is one third by setting $h=0$.

## Orthogonal planes and the nine remaining rows

The vectors $c,w-c$ in each group are orthogonal with squared norms
$y,Z$, since $(w,c)=y$ by the state equations. If $w=c$ then every
$A$ neighbor of $w$ is orthogonal to $w$ by triangle freedom,
contradicting its positive probability. The different planes are
mutually orthogonal by the singleton lists.

Write $u=P_C f_x$ and $t=(u,w)$ in each group. Here $P_B,P_C$
denote the full context projections. The products of $u$ against
$c,w-c$ are $h,t-h$ and those of $f_x-u$ are $0,-t$.
Applying Bessel to both vectors gives
$$
\sum\left(\frac{h^2}{y}+\frac{(2t-h)^2+h^2}{2Z}\right)\le X. \tag{2}
$$

Define $V_i=2(P_B+P_C)f_i-f_i$ for $i\in A$. These vectors have
squared norms $p_i$ by triangle freedom, sum to $3\psi$, and satisfy
$(V_i,\psi)=3p_i$. Set $U=3\psi-V_x$ and $R_i=V_i-U/9$ outside $x$,
so
$$
\sum_{i\ne x}R_i=0,\qquad
9\sum_{i\ne x}\|R_i\|^2=9(1-X)-\|U\|^2=8X.
$$

In each group let $L$ be the $k$ neighbors of $w$ in $A$, where
$1\le k\le9$. Put $D=9\sum_{i\in L}R_i$.
Since $P_B c=(y/W)w$ and $x$ misses $w$, we have
$(V_x,c)=h$ and $(V_x,w)=2t$. Each $i\in L$ misses the group,
so $(V_i,w)=(f_i,w)$ and $(V_i,c)=2(y/W)(f_i,w)$.
Thus
$$
(D,c)=(18-3k)y+kh,\qquad
(D,w-c)=(9-3k)Z-9y+k(2t-h).
$$
For $k<9$ put
$$
E=\frac{(D,c)^2/y+(D,w-c)^2/Z}{k(9-k)},
$$
and for $k=9$ put $E=0$. Since $D$ is a combination of the
$R_i$ with coefficients $9\mathbf1_{i\in L}-k$ of squared sum
$9k(9-k)$, Cauchy applied after projection onto each plane and
orthogonality of the planes give
$$
\sum E\le9\sum_{i\ne x}\|R_i\|^2=8X. \tag{3}
$$

## Completing squares

For each group we claim
$$
E+\frac{4h^2}{y}+\frac{2(2t-h)^2}{Z}-12h
\ge \frac{4(h-y)^2}{y}+\frac{2y^2}{Z}. \tag{4}
$$
If $k=9$ then $D=0$, so $h=y$ and $t=W$. The left side is
$8Z+2y^2/Z$. Otherwise put $v=2t-h$. Completing the square in $v$
uses
$$
\frac{(a+kv)^2}{k(9-k)}+2v^2\ge\frac{2a^2}{k(18-k)},
\qquad a=(9-3k)Z-9y.
$$
After division by $Z$, substitution in the left side of (4)
gives the lower bound
$$
\frac{3(12-k)}{9-k}\frac{(h-y)^2}{y}
+\frac{2y^2}{Z}
+\frac{2\big(3(k-3)Z-(9-k)y\big)^2}{k(18-k)Z}.
$$
The first coefficient exceeds four, proving (4).

Sum (4), use (3) and four times (2), and divide by four for the
first inequality of (1). For the second, Cauchy gives
$(h-y)^2/y+y^2/(2Z)\ge h^2/(y+2Z)$ and the same bound exchanging
$h,y$ in the numerators. Now
$1/(y+2Z)+1/(2Z)>1/(y+Z)$, as required.
