# Positive overlaps between the two tens

**Theorem.** In any positive GHZ realization with two tens, phase the
unit events toward the state. Let $A,B$ be their two isometries, $C$
the full third context projection, and
$$
T=\operatorname{Re}(A^*B),\qquad K=\operatorname{Re}(A^*CB).
$$
Use any dimension, either field, and any third size. Define disjoint
sets of positions $P=\{T_{ij}>0\}$ and $Q=\{K_{ij}>0\}$. In particular
the sign here is the sign of a **real part** after phasing.

For **every** binary matrix $H$ containing $P$ and avoiding $Q$,
$$
\begin{gathered}
|\det H|\ge4,\qquad |\det(J-H)|\ge14,\qquad
|\det(J-2H)|\ge5120,\\
2<\mathbf1^\top H^{-1}\mathbf1\le 5 .
\end{gathered}
$$
This extends the [sign-rank](TT_SIGN_RANK.md) and
[determinant](TT_SIGN_VOLUME.md) theorems to independent choices
at all negative overlaps. All determinant signs are fixed, and
the conclusions also hold for fractional choices in $[0,1]$.
Here $J$ is the matrix of ones. This gives the following consequences.

* Each of $P,Q$ contains a perfect matching. In fact one permutation
  parity outnumbers the other by at least four for $P$ and at least
  fourteen for $Q$.
* Any disjoint nonempty equal-sized column sets $U,V$ have a row with
  more $P$ positions in one set than non-$Q$ positions in the other,
  or with the sets reversed. Otherwise the entries can be chosen to
  balance the two counts in every row. The same holds for row sets.

Negative entries need not correspond to optional graph edges.
Changing them here is a **matrix test**. We do not infer a realization
with the altered support.

## Sign choices

Write $s=\sqrt p,t=\sqrt q$ for the unit state coordinates in $A,B$.
As the supports of $T,K$ are disjoint by triangle freedom, the real
contraction $F=2K-T$ preserves $t,s$ in both directions. For any
binary choice above put
$$
\Sigma=J-2H,\qquad Z=3\operatorname{diag}(s)\Sigma\operatorname{diag}(t).
$$
For each row set $w_i=(\Sigma_{ij}t_j)_j$, a unit column vector.
Then
$$
h_i=F_i w_i\ge3s_i,
$$
where $F_i$ denotes row $i$. Indeed choosing negative signs at all
nonzero $T$ entries and positive signs at all nonzero $K$ entries
would give $h_i=3s_i$ from $(T+2K)t=3s$. The allowed flips only
increase this quantity. Likewise for columns.

Thus $\langle Z,F\rangle_F\ge9$, so the singular values of $Z$
sum to at least nine. Also with $d^2=\|F\|_F^2-9$,
$$
\sigma_{\min}(F)\ge d,\qquad \|F-Z\|_F\le d\le1,
$$
by contraction and expansion. A strict increase at any row gives
$\|F-Z\|_F<d$, which forces invertibility of $Z$. With no increase
the proof in [sign rank](TT_SIGN_RANK.md#why-the-sign-matrix-cannot-be-singular)
applies verbatim. Both row and column identities hold and that
proof uses only contraction and the signed identities. In either
case [the weighted fourth moment proof](TT_SIGN_VOLUME.md) now
applies, giving $|\det\Sigma|\ge5120$. Interpolating from the initial
choice with exact row identities (and arbitrary signs where
$T_{ij}=K_{ij}=0$) preserves invertibility of $Z$
by convexity of the norm and the strict bound at every genuinely
increased choice. At the double zeros the exact initial choices
already have fixed sign by the same sign-rank proof. Thus the sign of $\det\Sigma$ is fixed.

## The scalar invariant still survives

For $y=\operatorname{diag}(t)^{-1}\Sigma^{-1}\mathbf1$ write
$b=t^\top y$. Since $Zy=3s$ and $F$ preserves the state,
$$
d^2\|y\|^2\ge\|(F-Z)y\|^2
=(b-3)^2+\|F(y-bt)\|^2\ge(b-3)^2+d^2\|y-bt\|^2 .
$$
Thus $b\ne0$, and normalizing $y$ by $b$ gives
$t^\top y=1$, $Zy=3\tau s$ for $\tau=1/b\in(0,2/3]$.

Write $\alpha=\|y\|^2\ge1$ and $f_i=F_i y$. Projection along $w_i$
and Cauchy give
$$
(f_i-\tau h_i)^2\le(\|F_i\|^2-h_i^2)(\alpha-\tau^2).
$$
We can replace $h_i$ by $3s_i$ in this inequality. Indeed moving
everything to the left gives a quadratic in $h_i$ with minimum at
$\tau f_i/\alpha$. By $F_i t=s_i$ and contraction,
$$
\frac{\tau f_i}{\alpha}
\le \frac{\tau(s_i+\sqrt{1-s_i^2}\sqrt{\alpha-1})}{\alpha}
\le \frac{\tau(1+s_i)}2 \le 3s_i .
$$
The second step is the largest eigenvalue of the two-by-two form
on $(1,\sqrt{\alpha-1})$ with diagonal $(s_i,0)$ and off-diagonal
$\sqrt{1-s_i^2}/2$. The last step follows from $s_i\ge1/8$ by
[the probability floor](TT_HIGH_FLOOR.md).

Sum the resulting inequalities. This time
$$
d^2(\alpha-\tau^2)\ge\|(F-Z)y\|^2
\ge (1-3\tau)^2+d^2(\alpha-1).
$$
Hence $(1-3\tau)^2\le1-\tau^2$ and $\tau\le3/5$.
The determinant identities of [sign rank](TT_SIGN_RANK.md#a-scalar-invariant)
now give all the binary claims, including fixed signs.

All three determinants are affine in each entry separately. Thus
each interpolated determinant is an average of the corresponding
binary determinants using the same weights. Fixed signs preserve
the bounds, including
$|\det H|<|\det(J-H)|\le4|\det H|$, equivalent to the claimed
inverse-sum interval by the determinant lemma.

## A quantitative test for entries that cannot be changed

For one binary choice $H$ and a set $U$ of cells, move each entry
in $U$ a fraction $\lambda\in(0,1]$ toward its opposite binary
value. All other entries stay fixed. Suppose this makes at least
one of the three matrices singular. Then
$$
\boxed{\sum_{(i,j)\in U}s_i t_j\Sigma_{ij}F_{ij}
\ \ge\ 3(1-\lambda)\sum_{(i,j)\in U}p_i q_j
      +\frac{d^2-\|F-Z\|_F^2}{12\lambda}.}
$$
In fact the changed weighted sign matrix $Z'$ must satisfy
$\|F-Z'\|_F\ge d$. Otherwise $Z'$ is invertible and the first scalar
calculation still gives $0<\tau\le2/3$, precluding singularity of
the changed adjacency and complement as well. Expand the squared
norm to obtain the displayed test.

In particular take $H$ to be the original contact matrix of the two
tens. For a contact with $\ell=(H^{-1})_{ji}>1$, reducing $H_{ij}$
by $1/\ell$ makes $H$ singular. Therefore
$$
T_{ij}\ge 3(1-1/\ell)\sqrt{p_i q_j}.
$$
For a noncontact use $\ell=((J-H)^{-1})_{ji}>1$ to get the same
bound on $2K_{ij}$. At $\ell=1$ the corresponding real overlap
must still be **strictly** positive by the binary theorem, since
a nonpositive one would permit flipping that cell entirely.
