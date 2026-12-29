# A signed triangle obstruction for four-regular pairs

Let $A,B$ be positive tens in a three-context GHZ realization, in any
dimension over the reals or complexes. The third context $C$ may have
arbitrary size. Suppose that the entire $A,B$ portion of a triangle-free
extension is a four-regular bipartite graph $H$. Listed incidences are allowed
to carry zero amplitude. Also write $H$ for its incidence matrix.

**Theorem.** On each side form a symmetric matrix
$$
G_A=HH^T-3I-J,\qquad G_B=H^TH-3I-J.
$$
Both have zero diagonal and row sums three. For an event $i$, let $d_i$
count the other events of its own side sharing zero or three neighbors
with it. With $G$ on the appropriate side, necessarily
$$
\sum_{i\in A\cup B}p_i\left((G^3)_{ii}-6d_i\right)>0. \tag{1}
$$
In particular, when every two rows and every two columns have one or
two common neighbors, the graph joining pairs sharing two must contain
a triangle **on each side**. Indeed in this case both matrices are
simple cubic adjacency matrices and their cube traces agree by the
singular values of $H$ on the complement of the constants.

**Closed Petersen support is impossible.** For $H=I+P$, where $P$ is
the Petersen adjacency matrix, $P^2=2I+J-P$ gives $G_A=G_B=P$. It has
no triangles. This removes the isoclinicity requirement in
[Corollary 3.25](../../exclusions/05-uniform-probabilities.md) and
closes the [template problem](../../exclusions/12-search-campaigns.md)
without classifying third-context neighborhoods.

## Reflection and the diagonal bound

Use the real singular value decomposition $S=U\Sigma V^T$ of
$S=J-2H$. Write $A,B$ also for the matrices of unit event vectors,
phased so $As=Bt=\psi$ for the vectors of positive square roots of
probabilities. Put $D_s=\operatorname{diag}(s)$ and similarly $D_t$.
Let $R=2\Pi_C-I$ and $F=A^* R B$. On incidences $F=-A^*B$ by
triangle freedom, while $A^*B$ vanishes off the incidences. Thus
$s^T(S\circ F)t=3$, by the state equations. The
[reflection identity](../../exclusions/14-pair-reflection.md) gives
$$
\begin{aligned}
0&\le\|A D_s U\sqrt\Sigma-R B D_t V\sqrt\Sigma\|_F^2\\
 &=2\sum_{i\in A\cup B} p_i(\sqrt M)_{ii}-6,
\end{aligned}
$$
where $M$ on each side is $SS^T/4$ or $S^TS/4$ respectively.
In either case $M=3I+G-J/2$.

The cubic polynomial in the reflection proof satisfies
$$
108f(x)=44+75x-12x^2+x^3,\qquad
108(f(x)-\sqrt{x})=(\sqrt x-1)^2(\sqrt x-2)^2(x+6\sqrt x+11).
$$
No two lists in either ten coincide, by merging to obtain a nine
opposite a ten, impossible by [the nine-event argument](../audit30/input/inputs.md).
Thus the off-diagonal entries of $G$ are in $\{-1,0,1,2\}$, giving
$(G^2)_{ii}=3+2d_i$ since the row sums equal three. On the constants,
$M$ has eigenvalue one while $3I+G$ has eigenvalue six. Hence
$$
108 f(M)=188I+30G-3G^2+G^3-17J,\qquad
f(M)_{ii}=\frac32+\frac{(G^3)_{ii}-6d_i}{108}.
$$
The reflection inequality proves (1) with a weak sign.

## Ruling out equality

If equality holds then both the squared norm and the positive
semidefinite gap $f(M)-\sqrt M$ vanish, the latter by strict positivity
of all the weights. Thus $M$ has spectrum in $\{1,4\}$. This implies
$$
G^2+G=2I+J
$$
on either side, by using the orthogonal complement of the constants
and then the row sums. On the diagonal this gives $d_i=0$. Hence $G$
is a simple cubic adjacency matrix. It has no triangles, since adjacent
vertices have no common neighbor.

Put $O=UV^T$. The singular values of $S$ are two and four, so
$$
O=(7I-M_A)S/12=(J-4H+G_AH)/6.
$$
Cancellation of $\sqrt\Sigma$ gives $A D_s O=R B D_t$. Taking Gram
matrices yields $O^TD_s^2O=D_t^2$ and therefore $D_sO=OD_t$ by
uniqueness of the positive square root. In particular $AO=RB$,
without needing uniform weights or connectivity. Direct multiplication
using the quadratic identity gives
$$
H O^T=(2J-5I-G_A)/3. \tag{2}
$$

For a unit event vector $z$ of $C$, put $u=A^*z$, $v=B^*z$.
Since $Rz=z$, we have $v=O^T u$. The support $T$ of $u$ is nonempty
since $z$ has positive probability. Every neighbor of $T$ in $B$
has zero entry in $v$ by triangle freedom, so $(Hv)_T=0$. Thus (2)
implies
$$
(5I+G_A[T,T])u_T=2(\mathbf1^T u_T)\mathbf1 .
$$
The matrix on the left is positive definite since the maximum degree
is three. The scalar sum therefore cannot vanish, even over the complex
numbers. Consequently
$$
\mathbf1^T(5I+G_A[T,T])^{-1}\mathbf1=1/2.
$$
For one or two vertices the left side is at most $2/5$. For three
vertices with zero, one or two edges it equals $3/5$, $8/15$ or
$11/23$ respectively. For $k=|T|\ge4$ with $e$ induced edges, Cauchy
bounds it below by $k^2/(5k+2e)\ge k/8$. Equality at $1/2$ would
require four vertices of internal degree three, giving a forbidden
triangle. This exhausts the possibilities and proves strictness.
