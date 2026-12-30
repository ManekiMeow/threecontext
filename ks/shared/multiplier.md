# Route A counterexamples for individual projector endpoints

Use the all-sixth-powers patterns at $p=1801,3457$ from the [multiplier study](../multiplier_fourth_witness.md). The graph has four rows, each indexed by $\mathbb F_p$. Put $H=(\mathbb F_p^\times)^6$, $h=|H|=(p-1)/6$. Two vertices have contact if their rows differ and their label difference belongs to $H$. Write $G$ for the orthogonality graph, the complement of the contact graph.

**Claim.** This graph is uncolourable. At $t=p$ it nevertheless satisfies the shared real tracial identities through order four and *all* the path Gram tests with each endpoint a vertex projector or the identity, even with arbitrary self-adjoint linear combinations of projectors in the middle. It satisfies completeness for every size-$p$ orthogonality clique. For $p=1801$ the [fifth-order obstruction](../multiplier_fifth.md) rules out actual projectors. For these two particular tables the remaining question concerns endpoints $R_C=I-\sum_{x\in C}P_x$ for arbitrary smaller mixed orthogonality cliques. The [unital family](unital.md) addresses that issue on different graphs without imposing the repeated-vertex identities of rays.

**Graph.** An edge in the field graph with differences in $H$ can be sent to $(0,1)$ by translation and scaling by $H$. The verifier checks that $H\cap(1+H)$ is independent. A four-way contact transversal is therefore impossible. The rows are also the only size-$p$ orthogonality cliques. Indeed the adjacency matrix for contacts is $(J_4-I_4)\otimes A$, with $A$ the field graph. For every nontrivial additive character, its sum over $H$ has modulus at most $(1+5\sqrt p)/6$. To see this, expand the indicator of $H$ on nonzero elements in the six multiplicative characters of order dividing six. The trivial character contributes $-1$ and the other sums have modulus $\sqrt p$ by the elementary Gauss sum identity. Three times this bound is strictly less than $h$. The least eigenvalue of the contact matrix is consequently $-h$, with eigenspace consisting of row contrasts constant within rows. Hoffman's bound gives independence number at most $4p h/(3h+h)=p$. Equality forces the centred indicator into that eigenspace and thus selects a whole row.

**Moments and symmetry.** Multiply the normalized trace by $h$. Assign $[\,]=ph$, $[x]=h$ and $[xy]=1$ for contacts. Cyclically collapse equal consecutive letters and set words containing a forbidden step to zero. Other words are triangles and four-cycles. The witness is invariant under row permutations, translations, multiplication of labels by $H$, cyclic shifts and reversal. The triangle has three distinct rows. For a four-cycle on field labels $(a,b,c,d)$ use $D,E,U,F$ respectively according to the row patterns
$$
  (i,j,i,j),\quad(i,j,i,k),\quad(i,j,k,j),\quad(i,j,k,l)
$$
where different letters in each pattern mean different rows. The labels in opposite positions may coincide in every pattern. One number is stored per orbit. For each of the 6 or 8 dihedral reorderings, affinely normalize the first two labels to $0,1$. Use the least resulting integer key. For a triangle the key is its last label. For a four-cycle with normalized labels $(0,1,c,d)$ the key is $p+4(pc+d)+2s+t$, where $s,t$ indicate unequal rows in the first and second opposite pair. The file gives a common denominator then key and numerator pairs. All triangle and four-cycle magnitudes are at most one.

**Completeness.** Normalize the two endpoint labels to $0,r$, where $r=0$ or one representative of each coset of $H$. Let $S=H\cap(r+H)$ and view $D,E,U,F$ as matrices indexed by $b,d\in S$. The checker imposes
$$
 D\mathbf1=E\mathbf1=\mathbf1_{r=0}\mathbf1,\qquad
 U\mathbf1=F\mathbf1=w,
$$
where $w_b=[0,b,r]$ for $r=1$ on three distinct rows and $w=0$ otherwise. It also checks $\sum_{b\in H\cap(1+H)}[0,b,1]=1$. These are exactly the insertions of a row identity into a path of two or one steps when the inserted row differs from both adjacent rows. If the inserted row agrees with an adjacent row only that adjacent vertex can survive. Consecutive repetitions reduce by idempotence. A single vertex has $h$ contacts in each other row and the empty-word normalization is automatic.

**Path positivity.** For endpoints in the same row, the middle projectors in the other three rows have block matrix with diagonal blocks $D$ and off-diagonal blocks $E$. For endpoints in different rows, the two remaining rows have diagonal blocks $U$ and off-diagonal blocks $F$. Thus the matrices to verify for each $r$ are
$$
 D+2E,\quad D-E,\quad U+F,\quad U-F.
$$
Middle vertices away from the common neighbourhood give zero rows unless they are endpoints. An endpoint in the middle duplicates the identity, and the identity column is a sum over any remaining row by completeness. This proves positivity on the entire real linear span. Summing over one or both endpoints in a full row proves every case with identity endpoints as well. In particular four-letter moments with an opposite vertex repeated are nonnegative since they are path diagonals.

**Exact checks.** For $r=0$ the two same-row tests are immediate from the repeated-vertex formula below. All other matrices are checked over the integers. For a matrix with zero row sums the verifier first adds a positive constant times $J$. This changes only the constant direction. For a positive scalar multiple $X$ of the resulting matrix the verifier proposes an integer $W$ by rounding a numerical Cholesky factor of a shifted matrix. It checks $X-WW^\top$ has positive diagonal and is strictly diagonally dominant, including explicit overflow bounds. The proof uses no numerical eigenvalue threshold.

## Stronger rational witnesses with some mixed-clique endpoints

The [rational witnesses](verify_ray.py) pass all of the above tests, plus the following two families of tests with one residual endpoint. The examples have $p=1801,3457$ respectively and $h=(p-1)/6$. Fix the root $(j,0)$ and choose a row $i$. Use the orthogonality clique $C$ containing all of row $i$ except the labels in $H$, together with the label $0$ in every other row. This is the largest clique with the prescribed extra vertices and only this row allowed to supply further vertices. We verify $M_{P_{(j,0)},R_C}\succeq 0$ in both cases $i=j$ and $i\ne j$. Every subclique inherits the result by adding positive vertex endpoint matrices. Translations allow any shared label in place of zero.

Use middle vertices in the three rows different from the root, with labels in $H$. This suffices by the common-neighbour zeros and the identity column rule above. Write $D_0,E_0,U_0,F_0$ for the matrices with both endpoint labels zero. For each of the four matrix types write $D_s,E_s,U_s,F_s$ for the sum over second endpoint labels in $H$, extending each matrix by zeros off its common-neighbour labels. Let $T_{bc}$ be the triangle moment at labels $(0,b,c)$ in three different rows, zero on forbidden steps. The residual is the sum over labels in $H$ in row $i$ minus the three exceptional projectors. For $i=j$ the diagonal blocks are $D_s-2U_0$ and the off-diagonal blocks are $E_s-F_0$. The two tests are therefore
$$
 D_s+2E_s-2(U_0+F_0)\succeq0,\qquad D_s-E_s-2U_0+F_0\succeq0.
$$
For $i\ne j$ put row $i$ first. The three diagonal blocks are $X=I-D_0-2U_0$ and twice $U_s-D_0-U_0$. The first row of blocks has off-diagonal blocks $Y=T-E_0-F_0$. The remaining off-diagonal blocks are $F_s-E_0$. Splitting into the difference and sum of the last two components and using a congruence with integer factors gives the tests
$$
 U_s-F_s-D_0-U_0+E_0\succeq0,\qquad
 \begin{pmatrix}X&2Y\\2Y&2(U_s+F_s-D_0-U_0-E_0)\end{pmatrix}\succeq0.
$$
All the blocks have zero row sums, so the last matrix may be tested with a positive constant times $J$ added to each diagonal block. The next test handles a family with both endpoints residual.

## Two residual endpoints with the same exceptional label

The same stronger witnesses also pass $M_{R_{C_i},R_{C_j}}\succeq 0$ for the cliques $C_i,C_j$ defined above, both when $i=j$ and when they differ. Vertices of $C_i\cup C_j$ give zero middle rows by orthogonality and idempotence. For surviving middle vertices $y,w$, cyclicity and reversal give
$$
 M_{R_{C_i},R_{C_j}}[y,w]=M_{y,w}[R_{C_i},R_{C_j}].
$$
Use the right side to evaluate each entry with the already constructed vertex endpoint matrices. In the $c=2$ or $3$ free rows of this path matrix, let $b$ indicate the common-neighbour label zero and $g$ indicate common-neighbour labels in $H\cup\{0\}$, using field labels before affine normalization. The coefficients of $R_{C_i}$ on each free row are $-b$, with $g$ added in row $i$ if free. If $i$ is an endpoint row, add the identity column once instead. Indeed the endpoint in that row has label in $H$ and its middle column duplicates the identity. If the two endpoints differ within this row, the identity column vanishes. The formula in `double_check.collect` evaluates the resulting bilinear form using diagonal blocks $A$ and off-diagonal blocks $B$. Each block entry has magnitude at most the denominator, and there are at most $3h+1$ coefficients of magnitude one on each side.

Simultaneous scaling of both middle labels by $H$ gives a block circulant with 19 or 14 orbits. The verifier shifts by a positive matrix on the kernel of row contrasts, which it checks directly. It then applies the same integer Gram residual test as before, computing the products by integral circular cross-correlations. FFTs and floating-point Cholesky only propose factors.

## Repeated vertices

The stored tables impose the repeated-vertex identities of rank-one projections while retaining all the preceding tests. Verify with `OPENBLAS_NUM_THREADS=1 python verify_ray.py 1801 3457`, `double_check.py` and `ray_1801.txt.xz`, `ray_3457.txt.xz`. In the normalization here,
$$
 [xyxz]=[xy][xz]/h .
$$
For $y,z$ in the neighbourhood of $x$ this is exactly $D_0=E_0=J/h$. Other cases reduce by idempotence or forbidden products. In particular these witnesses have $M_{P_x,P_x}$ of rank one. For arbitrary orthogonality cliques $C,D$ and $y\notin C\cup D$ the diagonal of a double residual matrix is now exactly
$$
 M_{R_C,R_D}[y,y]=\frac{(h-|C\cap N(y)|)(h-|D\cap N(y)|)}h,
$$
where $N(y)$ consists of the contacts of $y$. The two factors are nonnegative since $[yR_C]=[yR_C^2]\ge0$ by the vertex and identity endpoint test, and similarly for $D$. This checks every such diagonal. It does not imply full matrix positivity. The tests also do not require the real path matrices for two distinct endpoint rays to have rank at most two.

In fact the rank at every contacting pair is **57** at $p=1801$ and
**129** at $p=3457$. The two remaining rows have $|S|=29$ or 65 common
labels each. The integer residuals are strictly positive definite,
so $U+F$ has full rank (it has nonzero row-sum vector and receives no
shift). The matrix $U-F$ has kernel precisely the constants because its
shifted test is strictly positive definite. The rank is therefore
$2|S|-1$. Removing the identity direction still leaves rank
$2|S|-2$, whereas complex rays permit at most one. These witnesses
distinguish the repeated-vertex identities from the [rank condition
at distinct endpoints](unital.md).

To search for numerical proposals, install SciPy and from this directory run `python rays.py 1801 --eps 0.00005 --ee 0.005 --n 400 --prefix rays1801` and `python integer_seed.py 1801 rays1801.npy ray_1801.txt.xz`, or substitute 3457 throughout. The numerical search can depend on the platform. The search imposes the two fixed blocks during projection. Rounding fixes all the corresponding entries, adjusts the remaining entries on selected columns of the affine equations and checks the resulting equations with integers. The separate verifier needs neither SciPy nor the search.

## A uniform test for pairs of proper cliques

Both tables pass more residual tests without listing the cliques.
For $p=1801$ this includes **any two orthogonality cliques with total
size at most 82**, counting intersections twice. For $p=3457$ the
corresponding threshold is **256**. These bounds concern two endpoints
$R_C,R_D$ and allow the empty clique. A vertex endpoint can also be
represented as the remainder of its own row after the other vertices
are deleted, but that large clique need not meet these thresholds.

Here is the more general estimate. Let $A$ now be the full contact
matrix on $4p$ vertices, and put
$$
 m=|C|+|D|,\quad
 s=\max_y (|N(y)\cap C|+|N(y)\cap D|).
$$
Use $(b,\gamma)=(108,2)$ at $p=1801$ and $(150,3/2)$ at $p=3457$.
Whenever $h-b-\gamma s>0$ the condition
$$
 \frac{3-\gamma}{3h}
 \left(\frac{2b^2}{h-b-\gamma s}
 +\frac{9h^2m}{4p(4h-\gamma s)}\right)\le1                  \tag{1}
$$
suffices for $M_{R_C,R_D}\succeq 0$. Substituting $s=m$ proves
the stated thresholds.

To prove this, use the row identities to express the middle factor
as $W=\sum w_yP_y$. Middle columns in $C\cup D$ vanish in the desired
matrix. We may set those coefficients to zero and arrange for the
four row totals of $w$ to be equal. Indeed we can add a constant in
each row with the four constants summing to zero, then erase the
entries on $C\cup D$. For nonempty remaining rows of lengths $n_i$
and current totals $t_i$, choose constants $(t-t_i)/n_i$ and solve
for $t$. If any row is empty, take $t=0$ and use the empty row to
balance the constants.

The identity-endpoint form is $hI+A$. For any $u\in C\cup D$ the
form $M_{P_u,I}$ on these coefficients only uses the $3h$ neighbors
of $u$. Its diagonal blocks are $I$ and its off-diagonal blocks are
the symmetric triangle matrix $T$ above. The constant eigenvalue is
three. All others are at most $\gamma$. Indeed $I+2T\succeq0$ by
vertex endpoint positivity. The checker verifies
$T\preceq(\gamma-1)I/2$ on the complement of constants by an integer
Gram test after a shift in the constant direction. This bounds both
$I+2T$ on contrasts and $I-T$.

By expansion drop the nonnegative sum of the $M_{P_u,P_v}$ for
$u\in C,v\in D$. Let $B$ be the diagonal matrix of the indicator of
$C$ plus the indicator of $D$. The lower bound on the desired form is
$$
 w^\top(hI+A)w-\gamma s\|w\|^2
 -\frac{3-\gamma}{3h}\|B^{1/2}Aw\|^2 .
$$
Write $w=w_0+w_1$ with $w_0$ constant and $w_1$ summing to zero in
every row. The character estimate above gives $\|Aw_1\|\le b\|w_1\|$.
Also $Aw_0=3h w_0$. Thus the first two terms together are at least
$$
 (4h-\gamma s)\|w_0\|^2+(h-b-\gamma s)\|w_1\|^2 .
$$
For the last term use
$\|B^{1/2}Aw\|\le3h\sqrt{m/(4p)}\|w_0\|+\sqrt2 b\|w_1\|$.
Weighted Cauchy–Schwarz now gives (1).
