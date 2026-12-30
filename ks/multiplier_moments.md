# Rank obstructions for the multiplier examples

The 10 index-4 and 19 index-5 patterns listed in
[§5.7](../RESULTS.md#57-route-a-multiplier-families-no-quadratic-or-cubic-examples-a-finite-quartic-list)
all fail. This includes the nine index-5 unions and the possibility of
additional zeros. No flatness, phase constraint or covariant realization is
assumed. The [full enumeration](multiplier_theorem.md) verifies that these are
all the cases left after the integer neighbourhood tests.

| Group of patterns | Shared triples | Four-projector products | Aggregated projections | Total excluded |
|---|---|---|---|---|
| Index 4 | 193b, 281, 337, 353, 457 | 97, 137, 157, 173, 193a | — | 10 |
| Index 5, one class per pair | 191, 211b, 241, 251, 281, 631, 701, 941 | 211a | 761 | 10 |
| Index 5, unions | — | 131 (twice), 151, 191, 211 (twice), 241, 251, 271 | — | 9 |

The table assigns a single certificate to each graph and does not claim the
listed method is necessary. Letters distinguish files with the same prime.
For the unions the reader [multiplier_catalog.py](multiplier_catalog.py)
uses the saved PASS lines, modulo basis permutations and common multiplication.
It uses the least primitive root convention of `cyclo4.py`.

## Setup

Vertices are $(i,x)$ in four parts, with $x$ modulo $p$.
Write $H$ for the graph of **allowed** nonorthogonal pairs. A cross pair
$(i,x),(j,y)$ is allowed when $y-x\in S_{ij}$. Each set is a union of
cosets of the multiplicative subgroup $K$ of order $h=(p-1)/e$.
Write $G=\overline H$.

Suppose each vertex $x$ has an orthogonal projector $P_x$ of rank $r$ in
dimension $pr$, with $P_xP_y=0$ on $G$-edges. The projections in each part
sum to $I$. For words in the projectors, let $t$ denote $h/r$ times the
average real trace over simultaneous permutations of the labels by
translations and multipliers in $K$. We may also include automorphisms
combining part permutations and common nonzero multipliers. The average
preserves positive semidefiniteness and all linear identities used below.
Only the prescribed zeros must have these symmetries.

Write $t(xy\cdots)$ for $t(P_xP_y\cdots)$. Cyclic rotation preserves trace.
Reversal preserves its real part. A forbidden consecutive pair, including
the last and first letters, makes the moment zero. Within each part pair
one representative of each offset coset suffices. The sum of the resulting
pair moments is one by completeness. Each pair moment belongs to $[0,1]$.
In particular it equals one on any allowed pair between parts joined by a
single coset. Every triangle or four-letter moment used below has absolute
value at most one by Hilbert–Schmidt Cauchy–Schwarz on the two consecutive
products, duplicating the middle projector for a triangle.

## Shared triples

For each root $x$, take the Gram matrix of $P_yP_x$ over $y\in N_H(x)$,
using the averaged and scaled real Hilbert–Schmidt inner product. The
diagonal entries are one in the single-coset case. An off-diagonal entry is
zero or $t(xyz)$. Each triangle has the same variable at all three roots.
This is the extra constraint over separate neighbourhood theta tests.

For three parts $a<b<c$, fix the offset on the first two parts to
$\min S_{ab}$ by translation and scaling. Denote the triangle variables by
$w_z$, indexed by the coordinate in part $c$. They obey $\sum_z w_z=1$
and $|w_z|\le1$. An integer vector $v$ gives $v^TMv\ge0$ on any local
Gram matrix $M$. The checker sums such quadratic forms, collecting a
diagonal constant and coefficients $c_z$ for each triple of parts. For
any integer $k$,

$$
\sum_z c_z w_z \le k+\sum_z |c_z-k|.
$$

The checker takes a median for $k$. The resulting total upper bound is
strictly negative. The short recurrence in the file only encodes integer
test vectors. No approximation to an eigenvalue enters the proof.

## Four-projector products

Choose endpoints $x,z$ in distinct parts. Index rows by common neighbours
$y$ in the two remaining parts. Use the matrix

$$
M_{xz}[y,w] = t(xyzw).
$$

It is the Gram matrix of the products $P_zP_yP_x$ with the same averaged
inner product. It is positive semidefinite even for orthogonal endpoints.
This last case supplies important constraints. The verifier uses the
following equalities.

1. The sum of a row over the intermediate part of $w$ equals $t(xyz)$.
2. Summing $t(xyz)$ or $t(xyzy)$ over a third part for $z$ gives $t(xy)$.
3. For distinct $x,z$ in the same part, summing $t(xyzw)$ over the part
   of $w$ gives zero. Rotation of the word identifies these with entries
   of matrices whose endpoints lie in different parts.
4. For multiple cosets use the pair sum from the setup.

All follow by inserting one resolution of $I$. One representative per
orbit suffices. Skipping equalities would only weaken the test.
In [multiplier_cycles.txt](multiplier_cycles.txt), each name is followed
by one row of integer multipliers for these relations, then rows beginning
with a zero-based block number and an integer vector $v$. The verifier sums
$v^T M_{xz}v$ and subtracts the indicated linear combination of zero
relations. It obtains a constant $C$ and residual coefficients $c_i$ with

$$
0\le C+\sum_i c_i t_i\le C+\sum_i |c_i|<0 .
$$

At $p=97$ there are eight blocks, $C=-10^{12}$ and the sum of absolute
errors is $236220341$. Thus even a strict subpattern respecting all the
prescribed orthogonalities fails. The obstruction uses the four bases
jointly. It leaves the separate problem of a single sparser transition
matrix untouched.

**A quantitative gap.** The checker also reports a rational lower bound on
$D/r$ for rank-$r$ projections in arbitrary dimension $D$. Put
$\epsilon=D/r-p$. The uncovered projection $R_i=I-\sum_{x\in i}P_x$
has trace $r\epsilon$. A missing resolution in the trace of a word costs
at most $h\epsilon/p$ in our normalization. Indeed, after cycling $R_i$
to the front, apply Cauchy–Schwarz with the two factors $R_iP_a$ and
$P_bR_i$ at its ends and a contraction in between. Averaging over translations
gives $\mathbb E\operatorname{tr}(R_iP_a)\le r\epsilon/p$ for each end.
Replacing a one-coset pair moment by one costs at most $\epsilon/p$, by
summing over the whole other part. The upper bounds $|t_i|\le1$ still
hold. Thus for the list $\lambda$ of equality multipliers we have

$$
\frac{D}{r}\ge p+\frac{p(-C-\sum_i|c_i|)}
{(h+1)\sum_j|\lambda_j|}.
$$

## Aggregated projections for a common offset set

Suppose $S_{ij}=K=-K$ for every part pair. Set
$Q_x=\sum_{i=0}^3 P_{(i,x)}$ at each coordinate. It is a projection of
rank $R=4r$ since zero is a forbidden offset, and $\sum_x Q_x=4I$.
For different coordinates $Q_xQ_y=0$ unless $y-x\in K$.
Use $u$ for the averaged real trace scaled by $h/(3R)$, so that
$u(Q_0 Q_b)=1$ for $b\in K$. Indeed, the sum before scaling over those
$b$ equals $3R$.

For one $a$ per nonzero multiplicative coset, taking $a=1$ for $K$,
form the Gram matrix $M_a[b,c]=u(Q_0Q_bQ_aQ_c)$ on $b,c\in K\cap(a+K)$.
The sum of the corresponding products $Q_aQ_bQ_0$ equals $2Q_aQ_0$ by
subtracting the endpoints from the resolution $4I$. Hence
$M_a\mathbf1=0$ for $a\ne1$ and $\mathbf1^TM_1\mathbf1=4$. Moreover

$$
h\sum_a\operatorname{tr} M_a
=\sum_{b\in K}\sum_{x\ne0,b} u(Q_0Q_bQ_xQ_b)
=\sum_{b\in K}\big(3-u(Q_0Q_bQ_0Q_b)\big)\le3h .
$$

For each $a$, the certificate gives a symmetric correction $E_a$ such that
$\sum_a\langle E_a,M_a\rangle=0$. The checker verifies cancellation by
counting signs on each affine orbit of words modulo cyclic rotation and
reversal. The matrices

$$
Z_a=10^6 I-751000\,[a=1]J+E_a
$$

are positive definite on the required spaces, the whole space at $a=1$
and $\mathbf1^\perp$ otherwise. The verifier uses fraction-free elimination
on integer matrices. Thus $0\le\sum_a\langle Z_a,M_a\rangle\le-4000$,
a contradiction.

A weighted variant uses an integer sequence $v$ on $K$ and its
autocorrelations $\lambda(t)=\sum_b v_b v_{tb}$. The centre Gram matrix
$L[b,c]=u(Q_0Q_bQ_0Q_c)$ is positive semidefinite, has row sums three and
is invariant under simultaneous multiplication by $K$. The map
$(a,b)\mapsto t=1-a/b$ on the diagonals above is a bijection onto
$K\setminus\{1\}$. Translation by $-b$ and scaling by $-1/b$ give
$M_a[b,b]=L[1,t]$. The sum of the diagonals weighted by
$\lambda(1)-\lambda(1-a/b)$ is therefore
$3\lambda(1)-v^TLv\le3\lambda(1)$. The same positivity check works
with these diagonal coefficients and a penalty exceeding $3\lambda(1)/4$.

## Verification

Run the following from the repository root with standard Python and
assertions enabled.

```sh
python ks/multiplier_triples.py
python ks/multiplier_cycles.py
python ks/multiplier_aggregate.py ks/cayley4_candidate_e5_p761.json
```

The optional programs ending in `_search.py` search for certificates.
The triple search uses NumPy and SciPy, the cycle search also uses CVXPY
and SCS, and the aggregated search uses NumPy. Their floating-point output
becomes a proof only after rounding and exact verification. For example,
`python ks/multiplier_cycles_search.py /tmp/cycles.txt p97` reproduces
a certificate for the smallest quartic graph on this setup.
