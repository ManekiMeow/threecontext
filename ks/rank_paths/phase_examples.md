# Local planes need not come from rays, even in a mixture

**Proposition.** With four disjoint covers of size nine there is a table
passing every [shared path test](../shared/unital.md#the-implication-being-tested),
including all incomplete cliques, and satisfying
$$
 \tau(xyxz)=p_{xy}p_{xz},\qquad
 \operatorname{rank}_{\mathbb R} M_{x,z}\le 2,\qquad
 p_{xy}=\tau(xy).
$$
It is outside the convex hull of fourth-order tables of complex rays.
All allowed contacts have positive pair moment. The graph admits
colourings and even a real realization with the same pair moments.
Thus this rules out a method for proving the rank-constrained conjecture.
It does not refute that conjecture.

## Nine incompatible angles

Index both axes of a $3\times3$ array cyclically by $0,1,2$. Set
$$
 L=\begin{pmatrix}1&1&2\\1&2&1\\2&1&2\end{pmatrix},
 \qquad C_{rs}=\cos(2\pi L_{rs}/5).
$$
In each row, and in each column, the three numbers $C$ are the cosines
between three successive unit vectors in a plane, including the last
and first. In units of $2\pi/5$ one can take successive turns
$(1,1,-2),(1,-2,1),(2,1,2)$ for the three rows, and likewise for the
columns. The only other choice on each line reverses all three signs.
No two of the three vectors on any line are parallel.

There is **no** common choice of signs for the nine turns closing
both the rows and the columns modulo five. Indeed write $a,b,c=\pm1$
for the multipliers of the three displayed row choices. Closure down
the first column requires $a=b=-c$, while the second requires $a=b=c$.
Thus there is no array of unit complex numbers $Z_{rs}$ with
$$
 \Re\left(Z_{rs}\overline Z_{r+1,s} Z_{r+1,s+1}
                   \overline Z_{r,s+1}\right)=C_{rs}.
$$
The products inside parentheses would telescope to one on every line.

## Embedding the angles in a four-cover table

In $\mathbb R^3$ let $U_0,U_1$ be the reflections
$I-2uu^T/(u^Tu)$ for $u=(1,1,1)^T,(1,2,4)^T$ respectively.
Each matrix and $U_0^TU_1$ have no zero entry.
In $\mathbb R^3\otimes\mathbb R^3$ start with the following four bases,
one for each type $A,B$ and choice $t=0,1$.
$$
 A^t_{i,a}=e_i\otimes U_t e_a,\qquad
 B^t_{j,b}=U_t e_b\otimes e_j.
$$
Use the actual real ray moments through length four except for
alternating words of type $ABAB$ and cyclic shifts. Whenever the two
$A$ indices $i,i'$ differ and the two $B$ indices $j,j'$ differ, multiply
the real fourth moment by $C_{rs}$, where
$\{i,i'\}=\{r,r+1\}$ and $\{j,j'\}=\{s,s+1\}$ modulo three.
The definition uses unordered pairs, so it respects cyclic shifts and
reversal. It leaves all reductions, bounds and opposite repeats intact.

**Bases.** All $A$ rays contact all $B$ rays. On one side, a clique
can use only one value of $t$ at any fixed index $i$, and can use
all three rays there. Every clique extends to a full one by completing
such triples, and every full clique has that form. For any full $A$
clique, consider insertion between two $B$ letters with indices $j\ne j'$.
At each $i$ the correction sums to zero over $a$, by
$\sum_a (U_t)_{ja}(U_t)_{j'a}=0$. All other insertions give either
no correction or the same identity with sides exchanged. This proves
all full-clique relations.

**Path matrices.** Only endpoints of the same type with distinct
indices have any changed entries. For $A$ endpoints $x,z$ of indices
$r,r+1$ the only nonzero middle vectors come from $B$. For a middle
ray $y=B^t_{j,b}$ take the vector
$$
 \langle x,y\rangle\langle y,z\rangle\,v_j,
$$
where the three planar unit vectors $v_j$ have successive cosines
given by row $r$. For $B$ endpoints use a column. All remaining vertex
matrices are unchanged and have rank at most one. Since every clique
can be completed, its remainder can be replaced in each endpoint by
a sum of vertices using the full-clique relations. Thus all required
quadratic forms are positive semidefinite.

**Colourings.** Fix one index for both $A$ covers and one for both
$B$ covers, and choose arbitrary second labels. The resulting four
rays contact each other and meet every full clique.

## Why averaging cannot explain this table

Suppose that an ensemble of complex ray tables has this mean.
The identity $\tau(xyxy)=p_{xy}^2$ forces the variance of every
pair probability to vanish. Consequently all component tables have
the same pair probabilities almost surely.

Restrict to $x_r=A^0_{r,0}$ and $y_s=B^0_{s,0}$. Divide each alternating
fourth moment by the positive product of the four overlap magnitudes.
The real starting overlaps factor as a function of $r$ times a
function of $s$, so their four signs multiply to $+1$. The nine
normalized moments of the mean are exactly $C_{rs}$.

Each row specifies a unit-diagonal Gram matrix of three vectors. This
matrix is an extreme point of the set of real positive semidefinite
unit-diagonal matrices. To see it, write the matrix as $V^TV$, where
the columns of $V$ are the three planar vectors. In any decomposition
as a mean of positive semidefinite matrices, every summand annihilates
$\ker V$ almost surely. It therefore has the form $V^T S V$ for a real
symmetric $2\times2$ matrix $S$. Its unit diagonal says that the
quadratic form $S-I$ vanishes on three different lines, so $S=I$.

Each individual ray model gives precisely such a unit-diagonal Gram
matrix on each row, from the unit phases of the three two-step paths.
Thus it would have to reproduce all nine cosines. Taking $Z_{rs}$ to
be the phase of $\langle x_r,y_s\rangle$ contradicts the incompatible
turns above. This also excludes an arbitrary probability mixture.

[Exact finite checks](pentagon.py) verify the two frames and all
choices of the turns by integer and rational arithmetic.

## A smaller example explained by a mixture

For comparison there is a four-cover example in dimension eight where
a mixture does work. Take two real $4\times4$ Hadamard matrices
$H,H^T$ normalized by $1/2$, with
$$
 H_{ra}=(-1)^{r_0a_0+r_1(a_0+a_1)},\qquad r=r_0+2r_1,\quad a=a_0+2a_1
$$
before normalization. For each cover $k=0,1,2,3$ use four coordinate
vectors tensored with the normalized direction $(1,k)$, and four
columns of the normalized Hadamard matrix tensored with the normalized
direction $(-k,1)$. Average the two fourth-order tables. All pair
probabilities agree, all clique tests are convex, and each vertex path
matrix is a sum of two positive matrices of rank at most one.

In the block joining coordinate vectors of one cover to Hadamard
vectors of another, the normalized alternating fourth moment at
distinct rows $r,s$ and distinct columns $a,b$ is $-1$ if
$r\mathbin{\mathrm{xor}}s=a\mathbin{\mathrm{xor}}b$ and zero otherwise.
Gauge the first row and column of unit overlap phases to one.
Rows one and two, numbered from zero, must have phases
$(1,-1,\epsilon i,-\epsilon i)$ and $(1,\eta i,-1,-\eta i)$,
with $\epsilon,\eta=\pm1$. Their componentwise quotient must have
opposites at positions $0,3$ and at positions $1,2$. The first
condition forces opposite signs and the second equal signs.
Thus no single ray table works. See the [exact check](mixture.py).
