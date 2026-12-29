# An upper determinant bound from the sign Gram gap

**Theorem.** For two positive tens, let $H$ be their binary adjacency
in any triangle-free extension. Then
$$
\boxed{y=|\det(J-2H)|/512\le120.}
$$
This holds for any third size and dimension, over either field.
Together with the [lower bound](TT_SIGN_CUTOFF.md) it leaves
$21\le y\le120$. The upper bound uses the physical support
hypothesis in the [Gram defect theorem](TT_SIGN_DESIGN.md).
It does not assume that deleting negative contacts preserves that
hypothesis.

Here is a short reduction to small principal determinants. Run
**python3 -B -S tt_sign_upper.py** for the [rational comparisons and
small determinant checks](tt_sign_upper.py). The only input about
realizability is that $\mathcal V\ge192$.

## Parity blocks

Let $S=J-2H$, $P=SS^\top$. Assume $y\ge121$, since $y$ is integral
by subtracting the first sign row from every other row. Thus $P$
is positive definite. Split the rows into even and odd degrees,
writing $X,Y$ for the diagonal blocks and $C$ for the mixed block.
Use $k,n$ for the block sizes, $k+n=10$. Off the diagonal the entries
within a block are congruent to two modulo four, those across to
zero. For any principal submatrix of order $m$ within one block,
the determinant is at most
$$
b_m=(8+2m)8^{m-1},\qquad b_0=1 .
$$
Indeed the eigenvalues have mean ten and sum of squared deviations
at least $4m(m-1)$. Move all eigenvalues toward ten in the same
proportion until equality. The determinant can only increase by
concavity of the logarithm. The new maximum is at most $8+2m$ by
Cauchy on the remaining deviations. The quadratic interpolant to
$\log x$ at eight (double) and $8+2m$ (simple) is an upper bound
on this interval of positive eigenvalues, by the positive third
derivative and the sign of $(x-8)^2(x-8-2m)$. Its sum agrees with
the sum for $8,\ldots,8,8+2m$, as their first two moments agree.
This proves the bound, including $m=1$ directly. Thus
$\det P\le b_k b_n\le(144\cdot512)^2$ by the block determinant
inequality. In particular neither block is empty.

A useful refinement applies after isolating $t$ entries of a parity
class of size $j=t+m$. Suppose the determinant on those indices is $D$,
and in the remaining block $B$ all off-diagonal entries have magnitude
two. If the Schur complement $B-W$ loses at least $a$ per diagonal
entry, the class determinant is at most
$$
D b_m(1-a/(8+2m))^m . \tag{1}
$$
Indeed $W$ is positive semidefinite, $\|B\|\le8+2m$ by row sums,
and $\operatorname{tr}(B^{-1}W)\ge ma/(8+2m)$. Apply AM–GM to
the eigenvalues of $I-B^{-1/2}WB^{-1/2}$. The case $m=0$ is direct.

## Large entries and mixed entries

An off-diagonal magnitude at least eight gives
$\det P\le36\cdot10^8$ by isolating the two indices. Two entries
of magnitude six on distinct unordered pairs give either two disjoint
minors of determinant $64$, or a triple of determinant at most
$10(10-36/10)^2=2048/5$ by conditioning on the common index.
Bound the rest of order $l=6,7$ by $\max_i b_i b_{l-i}$.
A single pair of magnitude six belongs to one parity class.
In (1) take $t=2,D=64,a=8/16$, since each cross column into this
pair has squared norm eight and the pair has operator norm sixteen.
Multiply by the other class bound. Each case gives $y<121$.

Now the off-diagonal block $C$ has only $0,\pm4$, and both diagonal
blocks have off-diagonal magnitudes two. The determinant ratio
$$
R=\frac{\det P}{\det X\det Y}
=\prod_i(1-\sigma_i^2),\qquad
\sigma_i=\sigma_i(X^{-1/2}CY^{-1/2})
$$
can only increase if we restrict to subsets of either class. Indeed
the whitened submatrix is a compression by isometries, e.g.
$X^{1/2}U(U^\top XU)^{-1/2}$ for a column selection $U$ on
the first side, so its ordered singular values cannot increase.

If $C$ contains two nonzeros on disjoint rows and columns, retain
these two rows and columns. Switch signs to make both diagonal
blocks have off-diagonal $+2$. Substitution of the 36 possibilities
for the mixed entries gives determinant at most $6400$, hence
$R\le6400/96^2=25/36$ and $y\le120$.

Otherwise all nonzeros, if any, share one index. Put it in $X$ and
write $C=e_i v^\top$. Then
$$
R=1-(X^{-1})_{ii} v^\top Y^{-1}v,\qquad
(X^{-1})_{ii}\ge b_{k-1}/b_k=:r_k .
$$
The second bound follows by the scalar Schur complement since the
other $k-1$ couplings have squared norm $4(k-1)$ and the remaining
block has norm at most $8+2(k-1)$. If $v$ has at least two nonzeros,
$v^\top Y^{-1}v\ge32/12$ by restricting to their two positions in
the variational formula $\max_w(2v^\top w-w^\top Yw)$.
This gives $y<121$ for all sizes. A single mixed entry gives
$R\le1-16r_k r_n$.

## Small principal determinants

Order the classes so $k\le n$. For a block $B$ of size $j$ write
$L(B)=\det B/2^{2j-1}$. It is integral by dividing by two and
subtracting the first row from the others. If $j$ is even then $L(B)$
is even. To see this, switch signs so the first row off the diagonal
is positive. After dividing the matrix by two, take the Schur
complement of the first diagonal five, then multiply this complement
by $5/2$. This gives an integral matrix with diagonal twelve, of
odd order and determinant $5^{j-2}L(B)$. It is alternating modulo
two and hence singular there.

Call a block balanced if it can be switched to $8I+2J$. Then
$L(B)=(j+4)2^{j-1}$. Otherwise it has a triangle with negative
product, seen by making the first row positive. Switch such a
triangle to three negative entries. The triangle block $12I-2J$
has determinant $864$ and inverse $I/12+J/36$. Each coupling
column has three entries $\pm2$, so the diagonal loss is at least
$1+4/36=10/9$. Use (1) with these parameters.

**One mixed entry.** With $X',Y'$ the principal submatrices after
deleting its endpoints, the determinant lemma gives
$$
y^2=L(X)L(Y)-L(X')L(Y').
$$
For $k=1$ the bound $b_k b_n(1-16r_k r_n)$ already suffices.
For $k=2,3$ the negative triangle estimate on $Y$ times
$b_k(1-16r_k r_n)$ suffices unless $Y$ is balanced. Thus all
nontrivial blocks to check have order at most six. For each
such block switch the distinguished row positive and vary the
$\binom{j-1}2$ remaining signs. The checker uses every pair
$(L(B),L(B'))$, also allowing zero for a failed positivity test.
None of the differences above is a square at least $121^2$.

**No mixed entry.** Now $\mathcal V=160+8(k-5)^2$ gives $k\le3$,
and $y^2=L(X)L(Y)$. For $k=1,2,3$ the small factor is respectively
$5,12$ or one of $27,28$. A balanced $Y$ never gives a square in
the required range. Otherwise the triangle estimate gives $y<125$
when $k=1$, yet $5\mid y$. For $k=2$ it gives $y<132$, yet $12\mid y$
because $L(Y)$ is even.

For $k=3$ we need just the possible values of $L(Y)$ on an unbalanced
block of order seven. Switch a negative triangle as above, make all
four couplings from the first vertex positive, and permute the last
four positions to order their three-entry coupling columns. This
gives $\binom74=35$ multisets and six free signs on the remaining
four positions. The values with $28L(Y)\ge121^2$ are exactly
$528,540,560,576,624$. Multiplication by $27$ or $28$ never gives
a square in range. This completes the proof.
