# The adjacency matrix between two tens is nonsingular

**Theorem.** Take any positive three-context GHZ realization with two
tens, in arbitrary dimension over either field. The third context has
arbitrary size. In either ten-to-ten order let $H$ be the ten-by-ten
zero-one adjacency matrix of nonzero overlaps. Let $J$ be the matrix
of all ones and $\mathbf1$ the vector of all ones.

All three matrices
$$
H,\qquad J-H,\qquad J-2H
$$
are **invertible**. In fact for each matrix, its compression to
$\mathbf1^\perp$ on both sides is also invertible there, and
$$
\boxed{2<\mathbf1^\top H^{-1}\mathbf1\le5,\qquad
1<\frac{|\det(J-H)|}{|\det H|}\le4.} \tag{1}
$$
The determinants of $H$ and $J-H$ have opposite signs.

All conclusions hold **simultaneously for every choice** of the
following additional entries. At each zero of $H$ with no common
neighbour in the third context, replace the zero independently by
any real number in $[0,1]$. Thus the theorem applies to every
triangle-free extension. More generally the same freedom applies
when the two-step overlap through the third projection vanishes
by cancellation. The determinant signs are fixed throughout these
choices.

The proof below uses no prior small-size exclusion or computer check.

## A contraction and a weighted sign matrix

Write $g_i$ and $g'_j$ for the unit events of the tens with phases
chosen so $\psi=\sum_i\sqrt{p_i}g_i=\sum_j\sqrt{q_j}g'_j$ is the
unit state. Write $C$ for the third context projection and put
$$
F_{ij}=g_i^*(2C-I)g'_j,\qquad
\Sigma=J-2H,\qquad Z=3\operatorname{diag}(\sqrt p)\Sigma
                        \operatorname{diag}(\sqrt q).
$$
Use the full ten-by-ten complex reflection compression $F$. It is a
contraction and preserves the state coordinates in both directions.

First use binary entries. At a direct contact the product via $C$
vanishes by triangle freedom, and at a noncontact the direct overlap
vanishes. Thus $\Sigma_{ij}F_{ij}=g_i^*(2C+I)g'_j$ and
$$
\sum_j \Sigma_{ij}F_{ij}\sqrt{q_j}=3\sqrt{p_i},
$$
with the adjoint identity in the other direction. Hence $E=F-Z$ has
each row orthogonal to the corresponding row of $Z$. In particular
$9p_i\le1$ by the row norm of $F$, and similarly $9q_j\le1$.

Since $\|Z\|_F^2=9$, writing $d^2=\|F\|_F^2-9$ gives
$$
\|E\|_F^2=d^2,\qquad 0\le d\le1,\qquad
\operatorname{tr}(I-F^*F)=1-d^2,\qquad \sigma_{\min}(F)\ge d. \tag{2}
$$
The last inequality bounds the largest eigenvalue of $I-F^*F$
by its trace. If any permitted entry is strictly fractional, $F$
vanishes there while the magnitude of $Z$ strictly decreases.
Consequently $\|E\|_F<d$ in that case, with the same $d$.

## Why the sign matrix cannot be singular

If $Zv=0$ for a unit vector $v$, then
$\|E\|_F\ge\|Ev\|=\|Fv\|\ge d$. Thus all entries are binary
and equality holds. In particular $E$ vanishes on $v^\perp$.
The trace identity in (2) shows $F$ is isometric on $v^\perp$,
since the entire trace of $I-F^*F$ occurs at $v$.
Therefore $Z$ is a rank-nine partial isometry.

Thus $Z$ is a binary-choice contraction. It suffices to rule out any
such contraction, which will also prove $d>0$ since $d=0$ would
imply $Z=F$ in the binary case.

Both $I-ZZ^*$ and $I-Z^*Z$ are positive semidefinite, with respective
diagonals $\delta_i=1-9p_i$ and $\epsilon_j=1-9q_j$ summing to one.
Thus for distinct rows $i,k$ by Cauchy,
$$
\sqrt{\delta_i\delta_k}
\ge\sqrt{p_i p_k}\left|9\sum_j\Sigma_{ij}\Sigma_{kj}q_j\right| . \tag{3}
$$
Whenever the absolute value on the right is at least $a>0$, we
have $\delta_i+\delta_k\ge 2a/(9+a)$ for $a\le9$.
Indeed $81\delta_i\delta_k\ge a^2(1-\delta_i)(1-\delta_k)$ and
$\delta_i\delta_k\le(\delta_i+\delta_k)^2/4$.

Take two rows with the same parity of degree. The absolute value
in (3) is the absolute unweighted sign product corrected by signed
column deficits. The unweighted inner product is $2\bmod 4$ since the
Hamming distance is even. The correction has absolute value at most
one, so $a=1$ works, giving a deficit sum at least $1/5$.
The same reasoning applies to columns. In particular any four
columns have combined deficit at least $1/5$ by the pigeonhole
principle.

For the same-parity rows return to (3). An unweighted inner product
of magnitude at least six gives $a=5$. If its magnitude is two,
the ten terms consist of six of one sign and four of the other.
The four minority terms carry deficit at least $1/5$, so after
correction the magnitude is at least $2-1+2/5=7/5$.
Thus **every** same-parity pair costs at least $7/26$ in deficit.
There are at least four disjoint such pairs among ten rows, yet
$4(7/26)>1$. This excludes singularity of $Z$ and of $\Sigma$.

## A scalar invariant

Let $\Sigma x=c\mathbf1$ for nonzero real $x$. We know $c\ne0$.
Put $s=\mathbf1^\top x$, $y=\operatorname{diag}(\sqrt q)^{-1}x$
and $y_0=y-s\sqrt q$. Thus $y_0\perp\sqrt q$ and $Zy=3c\sqrt p$.

For a binary choice, project $y$ away from the conjugate transpose
of each row $Z_i$ before applying $E_i$. Row orthogonality and
Cauchy give
$$
|E_i y|^2\le\|E_i\|^2\left(\|y\|^2-\frac{|Z_i y|^2}{9p_i}\right).
$$
The row norm $\|E_i\|$ is constant over binary choices, since $F$
vanishes in the variable positions. For a fractional choice express
it as the mean of binary choices. By convexity of the squared modulus
on both terms, the same inequality holds with the **binary** norm
on the right. Summing and using $Zy=3c\sqrt p$ gives
$$
d^2(\|y\|^2-c^2)\ge\|Ey\|^2=|s-3c|^2+\|Fy_0\|^2
\ge |s-3c|^2+d^2\|y_0\|^2
$$
since $F$ preserves the state. Therefore $s\ne0$ and
$$
\tau=\frac{c}{s}=\frac{1}{\mathbf1^\top\Sigma^{-1}\mathbf1}
\quad\text{satisfies}\quad (1-3\tau)^2\le d^2(1-\tau^2)\le1-\tau^2 .
$$
In particular $0<\tau\le3/5$.

There is no nonzero vector of sum zero mapped to a constant
vector by $\Sigma$, so its indicated compression is invertible.
The same holds for $H$ and $J-H$ by linearity. On the unique
vector $x$ of sum one giving a constant image, the three images
under $\Sigma,H,J-H$ are respectively the constants
$\tau,(1-\tau)/2,(1+\tau)/2$, all positive. This proves full
invertibility and the inverse bound in (1). Finally the determinant
lemma gives
$$
2^{10}\det H=\det\Sigma\,(1-1/\tau),\qquad
2^{10}\det(J-H)=\det\Sigma\,(1+1/\tau).
$$
This proves the determinant assertions, including fixed signs by
continuity on the entire box of allowed replacements.

## Graph tests

* Any fixed choice of allowed edges gives an integer test via (1).
  In particular a regular pair of degree $k$ must have $1/5\le k/10<1/2$.
  If a realization is assumed, [the independent subcubic exclusion](../../exclusions/96-subcubic-independent.md)
  and [the four-regular theorem](FINAL_DEFECTS.md) exclude all these degrees.
* For **any** disjoint equal-sized nonempty subsets $U,V$ of columns
  there must be a row seeing strictly more of one set by forced
  contacts than it could see of the other even after all permitted
  additions. Otherwise choose the additions independently row by
  row to equalize the two counts. This would give a kernel vector.
  The same test applies to the complement and with the sides exchanged.
* More generally for a nonzero signed column weighting of sum zero,
  form the interval of attainable weighted neighbour sums for each
  row, allowing the fractional additions. The intervals must have
  empty common intersection by the compression statement. For
  weightings of sum one, their common intersection must lie in
  $[1/5,1/2)$.
