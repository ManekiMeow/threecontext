# The endpoint of the inverse-sum interval

**Corollary.** For any binary or fractional matrix $H$ allowed by
[the positive real overlap theorem](TT_POSITIVE.md),
$$
\boxed{2<\mathbf1^\top H^{-1}\mathbf1<5.}
$$
In particular the [scaled sign determinant floor of 21](TT_SIGN_CUTOFF.md)
implies $|\det H|\ge8$ and $|\det(J-H)|\ge29$. This holds with two
tens and any third size, for either field and in arbitrary dimension.

It suffices to prove strictness at every binary choice. Indeed the
remaining endpoint is $|\det(J-H)|=4|\det H|$, and these two
determinants have fixed signs and interpolate separately by the same
weights. In the binary case $21\le|\det(J-H)|-|\det H|<3|\det H|$
then implies the stated integer bounds. Interpolation retains them.

## Equality in both Cauchy estimates

Use the notation of [the scalar estimate](TT_POSITIVE.md#the-scalar-invariant-still-survives).
At the endpoint $\tau=3/5$, so
$$
(1-3\tau)^2=d^2(1-\tau^2)=1-\tau^2.
$$
Thus the real contraction $F$ has squared Frobenius norm ten and
is orthogonal. Since it was obtained by taking the real part of a
complex contraction, the latter is real. So are both transfer matrices
$T=A^*B$ and $K=A^*CB$ by disjoint support and $F=2K-T$.

Moreover every row attains equality in the scalar estimate.
The step replacing $h_i$ by $3s_i$ would be strict at $h_i>3s_i$
since $\tau(1+s_i)/2<3s_i$ for $s_i\ge1/8$. Thus all nonzero
entries of $T$ are on the support of $H$, and all nonzero entries
of $K$ on the complement.

Write $\Sigma=J-2H$, $Z=3\operatorname{diag}(s)\Sigma\operatorname{diag}(t)$
and take the real vectors
$$
y=\tau\operatorname{diag}(t)^{-1}\Sigma^{-1}\mathbf1,\qquad
x=\tau\operatorname{diag}(s)^{-1}\Sigma^{-\top}\mathbf1.
$$
Then $s^\top x=t^\top y=1$. Equality in row Cauchy means that the
part of $F_i$ perpendicular to the sign row $(\Sigma_{ij}t_j)_j$
is proportional to the perpendicular part of $y$. This last part
has squared norm $\|y\|^2-\tau^2>0$. Using the analogous column
equality gives real numbers $a_i,b_j$ satisfying
$$
F_{ij}-Z_{ij}
=a_i(y_j-\tau\Sigma_{ij}t_j)
=b_j(x_i-\tau\Sigma_{ij}s_i). \tag{1}
$$

None of these numbers vanish. If $a_i=0$, then $F_i=Z_i$
and $Ft=s$ gives $\sum_{j:H_{ij}=1}q_j=1/3$. This is impossible.
Any three columns have positive combined deficit. Otherwise all
three have $q_j=1/9$, making the corresponding columns of $F$
and $Z$ identical by equality in the signed identities and
Cauchy. Two such columns of the same degree parity cannot be
orthogonal, since nine times their product is two modulo four
corrected by at most one in absolute value. Thus any three columns
have total mass strictly below $1/3$ and any four strictly above,
using the cap $q_j\le1/9$ and strictness on the six missed columns.
The same reasoning applies to $b_j$.

## Two connected graphs

Both $H$ and $J-H$ have connected bipartite graphs. Indeed the
nonzero supports of $T,K$ are connected. Each map sends $t$ to
$s$ and its adjoint sends $s$ to $t$. If disconnected, the same
holds with the state coordinates restricted to any component,
giving at least two singular values equal to one. For $T$ this
contradicts [the upper cosine bound](TT_PRINCIPAL_TOP.md).
For $K=A^*CB$ an off-state isometric direction would already
give one for $CB$, contrary to [the mixed bound](TT_TRANSFER.md).
This proves the claim since the graphs of $H,J-H$ contain the
respective supports.

Divide (1) by $a_i b_j$. On the connected graph of $H$ the
quantities $(x_i+\tau s_i)/a_i$ and $(y_j+\tau t_j)/b_j$ agree
across every edge and hence have one common value. The same holds
with minus signs on the complement. Adding and subtracting these
constants gives both $s_i/a_i=t_j/b_j$ and $x_i/a_i=y_j/b_j$ for
every $i,j$, so $x=s$, $y=t$ by normalization. Equation (1) now gives
$$
1-9p_i=\|F_i-Z_i\|^2=a_i^2(1-\tau^2).
$$
As $s_i/a_i$ is constant, all $p_i$ are equal. Likewise $q_j=1/10$.

Now $Zt=3\tau s$ forces exactly two contacts per row of $H$.
Equation (1) makes $F$ constant on each of the two signs.
From $Ft=s$ and the signed identities these entries must be
$-1/2$ on $H$ and $1/4$ elsewhere. Two distinct rows sharing
$k$ contacts have product $(9k-2)/16$, never zero. This contradicts
orthogonality.
