# The classical maximum determinant bound in order eleven

Every $11\times11$ sign matrix has absolute determinant at most
$320\cdot1024$. In particular every ten-by-ten zero-one matrix $B$
satisfies $|\det B|\le320$, by adjoining a border of ones to
$J-2B$ and subtracting the first row from the others.

We give a self-contained verification of this classical upper bound.
Run **python3 -B -S order_eleven.py** for the [arithmetic checks](order_eleven.py).
No search over order-eleven sign matrices is needed.

## Duplicating rows outside a fixed principal submatrix

Switch sign rows so each has an even number of minus signs. Their
Gram has diagonal eleven and off-diagonal entries $-1\bmod4$.
Work temporarily with **all** positive definite symmetric matrices
of this form. There are finitely many since each off-diagonal
magnitude is less than eleven.

Maximize the determinant with a prescribed principal submatrix.
Consider two indices outside it with mutual entry of magnitude
at least three. Condition on all other indices. Write
$\left(\begin{smallmatrix}a&c\\c&b\end{smallmatrix}\right)$ for the
Schur complement, with $a\le b$. If $b>8$ these two indices must
have mutual entry three and identical rows toward the other indices.

Indeed, duplicate the links of the second index onto the first
and set their mutual entry to three. The new Schur determinant
is $b^2-(b-8)^2=16b-64>0$. If $a\le8$ the old determinant is at
most $8b<16b-64$. Otherwise
$$
|c|\ge3-\sqrt{(11-a)(11-b)}\ge a-8,\qquad
ab-c^2\le16b-64-(b-a)(16-a).
$$
Equality requires $a=b$, mutual entry three, and equality of the
two link vectors by equality in the positive definite inner product
of the inverse conditioning matrix. The same operation works if
we allow only off-diagonals $-1,3$ throughout.

Thus when the small case $b\le8$ is excluded, the free indices
split into blocks with entry three inside, minus one across, and
identical links to the fixed part within each block. For block sizes
$p=(p_i)$ their submatrix is $D-J$ with diagonal blocks of $D$
equal to $8I+4J$. Write
$$
w_i=p_i/(8+4p_i),\quad t=\sum_i w_i,\qquad
B(p)=\det(D-J)=(1-t)8^{\sum p_i-\#p}\prod_i(8+4p_i).
$$
For any two links $z,z'$ constant within the blocks, their product
against $(D-J)^{-1}$ is
$$
W(z,z')=\sum_i w_i z_i z'_i+
\frac{(\sum_i w_i z_i)(\sum_i w_i z'_i)}{1-t}. \tag{1}
$$
Both identities follow by the rank-one update formula.

For orders $0\le j\le9$ the unrestricted maximum is
$M_j=\max_{p\vdash j} B(p)$. Indeed $M_j>64M_{j-2}$ for $2\le j\le9$
by substitution. Induct on $j$ with no fixed part. A pair with
$b\le8$ would give determinant at most $64M_{j-2}$, so the duplication
argument applies. In particular $M_9=1358954496$ and
$64M_9<(320\cdot1024)^2=:T$. Hence for order eleven with **any**
fixed principal submatrix, a maximum above $T$ again has the indicated
block structure outside it.

## Two small principal submatrices to rule out

**An entry of magnitude at least five.** Fix its two positions as
the principal submatrix. Suppose the maximum exceeds $T$.
Let $x,y$ be the two diagonal losses in its Schur complement.
In (1), $z_i^2\ge2z_i+3$ for every allowed entry. Completing
the square gives $W(z,z)\ge\ell=\max(0,4t-1)$.
Thus $x,y\ge\ell$. The Schur determinant is bounded by
$$
(11-x)(11-y)-(5-\sqrt{xy})_+^2\le96-12\ell.
$$
For $\sqrt{xy}\le5$ use $2\sqrt{xy}\le x+y$. Otherwise the product
is at most $(11-\sqrt{xy})^2\le36$. For every partition of nine,
$(96-12\ell)B(p)\le T$, a contradiction.

**A connected noncomplete five-vertex subgraph.** We can now assume
only entries $-1,3$ and draw an edge for three. If a noncomplete
component has at least five vertices, start with an induced
three-vertex path, then add two vertices in order, each having an
edge to some preceding vertex. Fix the resulting submatrix $A$.
There are $7\cdot15$ possible pairs of extra rows.
For each partition $p$ of the other six positions, use (1) for
links $z_i$ with entries in $\{-1,3\}$. The determinant is
$$
B(p)\det\big(A-(W(z_i,z_j))_{i,j=1}^5\big).
$$
The checker verifies this is at most $T$ whenever positive definite.
It adds links one at a time, keeping columns belonging to equal
block sizes in lexicographic order by permutations. With $r$ rows
still to come, the current leading determinant can grow by at most
$(11-\min_z W(z,z))^r$ by the diagonal determinant bound.
This finishes the second exclusion.

## Why the remaining squares cannot occur

Each component is now a clique or a noncomplete connected graph
of order three or four. The latter is a three-vertex path, possibly
with a fourth vertex attached to a nonempty subset of it. Up to
interchanging the ends, the fourth vertex can meet the center, one
end, both ends, the center and one end, or all three.

Forming the determinants for these component partitions leaves
just four squares above $T$. In each case the square root is
$324\cdot1024$. In the table $K_j$ denotes a clique and $P_3$ a
path. The last two columns are eigenspace dimensions computed by
rational elimination.

| Components | Edges | At 8 | At 12 |
|---|---:|---:|---:|
| $6K_1+K_2+K_3$ | 4 | 3 | 5 |
| $7K_1+K_4$ | 6 | 3 | 6 |
| $4K_1+P_3+K_4$ | 8 | 3 | 4 |
| $6K_1+K_5$ | 10 | 4 | 5 |

If a sign factor existed, normalize its rows and columns to have
even parity simultaneously. For example normalize the rows first,
then normalize the columns. The number of column switches is even
since the total negative count was even. Its two Grams have the
same spectrum and hence the same number of edges by the trace of
the square. The table shows they agree after permutations. Thus
the reordered sign factor $X$ satisfies $XX^\top=X^\top X=G$ and
commutes with $G$. On a rational eigenspace of eigenvalue $h=8$
or $12$ of odd dimension $m$, its restriction has rational
determinant whose square is $h^m$, an impossibility. This proves
the required bound.
