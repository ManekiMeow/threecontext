# Eliminating mixed products at one root size

[Variance](JOINT_LIST_VARIANCE.md) · [Local means](JOINT_LIST_MEANS.md) · [Rank check](JOINT_LIST_COUPLING.md)

**At either root size separately, a one-parameter family of matrices
is equivalent to simultaneous completion of the degree-resolved variance
and local mean Gram.** The coefficients use only ordinary marked data.
This concerns unshifted Grams with free mixed coordinates. For the two
root sizes together there is still a shared scalar to match. The
six-direction Gram and the nonedge blocks impose further constraints.

## Two positive matrices with complementary cross blocks

Let $A,C$ be real PSD matrices of the same size, $B,D$ another such
pair, and $F$ rectangular. A real $X$ satisfying
$$
 \begin{pmatrix}A&F-X\\(F-X)^\top&B\end{pmatrix}\succeq 0,\qquad
 \begin{pmatrix}C&X\\X^\top&D\end{pmatrix}\succeq 0
 \tag{1}
$$
exists if and only if for every $t>0$
$$
 \begin{pmatrix} A+tC & F \\ F^\top & B+t^{-1}D \end{pmatrix}\succeq 0 .
 \tag{2}
$$
Equivalently, for all column vectors $u,v$,
$$
 |u^\top Fv|\le
 \sqrt{u^\top Au}\sqrt{v^\top Bv}+
 \sqrt{u^\top Cu}\sqrt{v^\top Dv}.                         \tag{3}
$$

**Proof.** Scale the two groups of the second matrix in (1) by
$\sqrt t,1/\sqrt t$ respectively and add the first matrix. This gives
(2). Testing the two columns $u,v$ bounds the absolute cross term by
the square root of $(u^\top(A+tC)u)(v^\top(B+t^{-1}D)v)$. Its infimum
over $t$ is the right side of (3), by limits if a factor vanishes.

To show that the scalar bounds give one common $X$, first suppose all
four diagonal blocks are positive definite. Let $\mathcal E(A,B)$
be the allowable cross blocks of a positive matrix with diagonal
blocks $A,B$. This set is compact and convex. By the Schur complement
it consists of $A^{1/2} U B^{1/2}$ with $U$ a contraction. We need
$F$ in the sum of $\mathcal E(A,B)$ and $\mathcal E(C,D)$.

Take any nonzero test matrix $H=L R^\top$, both factors of full
column rank $r=\operatorname{rank} H$. Let $P$ be positive definite with
$$
  P (L^\top A L) P=R^\top B R.
$$
For positive definite $M,N$ the equation $PMP=N$ has the solution
$M^{-1/2}(M^{1/2}NM^{1/2})^{1/2}M^{-1/2}$. Obtain $Q$ the same way
using $C,D$. By whitening one matrix and orthogonally diagonalizing
the other there is an invertible $S$ with
$$
 P=S\operatorname{diag}(p_i)S^\top,\qquad
 Q=S\operatorname{diag}(q_i)S^\top,\quad p_i,q_i>0 .
$$
Write $u_i=LSe_i,\ v_i=RS^{-\top}e_i$. Then $H=\sum_i u_iv_i^\top$.

The two arrays $B^{1/2}R$ and $A^{1/2}LP$ have identical Grams. An
isometry between their spans, extended by zero on the perpendicular
complement of the first span, gives a contraction $U$ carrying the
first to the second. Thus
$$
 U B^{1/2}v_i=p_i A^{1/2}u_i .
$$
The single matrix $A^{1/2}UB^{1/2}$ attains the upper Cauchy bound
$\sqrt{u_i^\top Au_i}\sqrt{v_i^\top Bv_i}$ for **all** the summands
at once. The same decomposition of $H$ attains the second set of
bounds using a possibly different contraction from $Q$. Consequently
summing (3) bounds $\operatorname{tr}(H^\top F)$ by the support
function of the sum of the two compact convex sets in direction $H$.
Separation proves membership. For singular blocks add $\epsilon I$ to
each. Inequality (3) persists. The resulting $X$ are uniformly bounded
by their diagonal Cauchy estimates for $0<\epsilon\le1$. A subsequence
as $\epsilon$ tends to zero gives (1) by closedness.

## Applying the criterion

Return to the notation of the linked notes, using $A$ again for the
root projection. Work with real parts of Hermitian Grams, so the argument
also applies to complex rays. Fix all coordinates except mixed products.

* In the stratified Gram $V$, retain the two centered lists and replace
  the two transfer columns of class $(3,3)$ by the sums over all
  degrees. This invertible change leaves four auxiliary columns
  (the two sums and the two double transfers), and two transfers for
  every remaining class.
* In the local Gram $L$, take the two exterior means first, then the
  same pairs of transfer classes, then the unprojected root classes.
  Use $(3,3)$ as omitted class. To change the omission in the code,
  the negative sum of all retained columns of a given kind represents
  the missing column, since the centered class vectors sum to zero.
  This too is an invertible change.

In both matrices the only variable entries are between the first two
columns and the transfer classes. By construction they change by
opposite amounts. At one root size all such changes are possible by the
[separate ranks](JOINT_LIST_COUPLING.md#exact-rank-calculation), subject
to exchange of the tens for root size eleven. For the latter assume
the fixed data and initial cross terms respect exchange, as they do for
physical averages. The chosen omission is fixed by reversal. Exchange
permutes the lists, double transfers, summed transfers, and remaining
classes and targets in both tests. Thus one may first allow arbitrary
changes, then average the two completions with their exchanges. The
changes still agree up to sign and now have the required symmetry.

Eliminate each Gram's auxiliary columns by a generalized Schur
complement. Explicitly, if the auxiliary block is $J$ and the other
columns have cross block $R$ against it, require $J\succeq0$ and
$R\ker J=0$. Subtract $RJ^\dagger R^\top$ on the retained indices.
These operations use fixed data only. The resulting matrices are
exactly of form (1), with $F$ the sum of the two reduced cross blocks.

For implementation one can avoid inverses. Keep the two auxiliary
groups separate, with zero products between groups. Add $V$ and $L$
on the shared indices after scaling the exterior means in $L$ by
$\sqrt t$ and its transfers by $1/\sqrt t$. Keep both auxiliary groups
unchanged. This larger matrix has no mixed coordinates. Its two Schur
complements give (2), and positivity also enforces the kernel
conditions. For $t=m/n>0$ one may instead scale the two groups of $L$
by $m,n$ and multiply $V$ by $mn$. This gives integer coefficients for
positive integers $m,n$.

A finite sample of $t$ gives necessary conditions. Sufficiency uses
**all** positive $t$. Nothing here excludes either open family of
physical graphs.

## Comparing with the small SDP

Run `python3 -B -S audit_list_pencil.py YZ` and repeat with `XYZ`.
The [check](audit_list_pencil.py) keeps the original basis of $V$ and
pulls the transfer columns of $L$ back to **all** degree classes by
representing the omitted one as a negative sum. This is equivalent to
the basis change above. It checks where mixed coefficients occur and
their exact cancellation, including both triangles of each matrix.
There are 72 affected entries at a ten and 32 at the eleven in $YZ$,
or 72 and 64 respectively in $XYZ$.

With NumPy and SciPy, omit `-S` and add `--probe`. As in the
[local SDP comparison](JOINT_LIST_MEANS.md#sensitivity-to-the-missing-grams),
add $\delta I$ to $V$ in its **original** basis, with $L$ unshifted.
After eliminating the unprojected root classes the necessary shift at
each $t$ is minus the least eigenvalue. The probe samples $\log t$ from
$-12$ to $12$ and refines around the best sample. All other coordinates
remain fixed at the [round 13 points](ROUND13.md#two-failed-proposals).

| Point | Root | Sampled $t$ after refinement | Required shift at this $t$ |
|---|---:|---:|---:|
| YZ | 10 | 0.10258 | 5.06323 |
| YZ | 11 | 0.04511 | 5.61623 |
| XYZ | 10 | 0.09540 | 6.49975 |
| XYZ | 11 | 0.04529 | 5.61753 |

The larger value in each case matches the numerical joint $V,L$ shift
to five decimal places. The eleven controls this diagnostic in $YZ$ and
a ten in $XYZ$. These samples supply no evidence of an additional cost
from matching the shared scalar at these two points. They do not prove
a global optimum over $t$ or an exclusion after reoptimization.
