# A limit of the rooted Gram test for support three

There is a real rooted model with support sizes $3,174,174$ in which
28 nested mixed orthogonal sets expand the state but every compatible
triple misses at least one of them. In fact these constraints already
fit in dimension 179. Thus the local Gram test with unbounded chains
cannot by itself prove a colouring through every support-three root.

For this model one can prove that the 28 prescribed mixed sets cannot
all be completed to bases in the union of four covers, even by raising
the dimension. The obstruction uses the common fourth cover.

## The local data

All lengths below are given before a common normalization. Let $A$
consist of three orthogonal vectors $q_1,q_2,q_3$, each of squared
norm 116. Each of $B,C$ consists of 29 groups of six mutually
orthogonal vectors, all groups in the same part orthogonal to one
another. In each group designate three singles $s_i$ of squared norm
three and three pairs $p_i$ of squared norm one. The index of a pair
is the single index omitted by the pair. In both parts set
$$
 \langle q_i,s_j\rangle=3\delta_{ij},\qquad
 \langle q_i,p_j\rangle=(1-\delta_{ij})/2.
$$
Write $B_l,C_l$ for group $l$ in the two parts. Prescribe
$B_l\perp C_m$ when $l<m$. In the order singles, pairs, prescribe
the cross Gram at equal positions to be
$$
 X=\begin{pmatrix}J-I&I\\I&0\end{pmatrix},
$$
where $J$ is the three by three all-ones matrix. Leave the opposite
triangular blocks free.

These data have a positive semidefinite completion. For each $l$ check
the fully specified list
$$
 A,\ B_1,\ldots,B_l,\ C_l,\ldots,C_{29}.
$$
Apply the same orthogonal change of coordinates to each index triple,
splitting off its constant direction. In each direction the group Gram
is $P=\operatorname{diag}(3,1)$. Write $D$ for the equal-position
cross block in that direction and $y$ for its overlap column against the
corresponding $A$ combination. The two cases give
$$
 \begin{array}{c|c|c|c|c}
 &D&y&y^TP^{-1}y&2y^T(P+D)^{-1}y\\ \hline
 \text{constant}&\begin{pmatrix}2&1\\1&0\end{pmatrix}
 &(3,1)^T&4&4\\
 \text{sum zero}&\begin{pmatrix}-1&1\\1&0\end{pmatrix}
 &(3,-1/2)^T&13/4&25
 \end{array}
$$
In each case $P-D\succeq0$ and $P+D\succ0$. The last two columns give
the squared projection onto one isolated group and onto the two groups
at $l$, respectively. Thus the total is $28\cdot4+4=116$ or
$28\cdot13/4+25=116$. This proves positivity and shows that each
$q_i$ belongs to the span of the displayed $B,C$ groups.

The 30 groups in each such list have rank 179, since $P-D$ has just
one null direction in total. Glue consecutive lists by an isometry on
their common vectors. The intersection with the entire preceding union
is already contained in the immediately preceding list, so an ambient
179-space suffices throughout.

Put $w=\sum_i q_i$. The sum in each of $B,C$ equals $w$ by the prescribed
inner products and squared norms. The group sums in $B_l,C_l$ agree
since their common squared norm and mutual inner product are 12.
The normalized state is $w/\sqrt{348}$, and its projections onto
the event rays are exactly the indicated vectors divided by
$\sqrt{348}$. There are no repetitions. Different positions are
distinguished by the group sums, and at equal positions the prescribed
inner products exclude parallelism.

For $1\le l\le28$ set
$$
 S_l=B_1\cup\cdots\cup B_l\cup C_{l+1}\cup\cdots\cup C_{29}.
$$
Each $S_l$ is orthogonal and expands $w$. To hit all of them a
nonorthogonal pair from $B,C$ must have equal positions. Indeed an
earlier $B$ position is forbidden and a later one leaves a gap.
At equal positions, $X$ permits only pairs with disjoint $A$ supports.
Thus no compatible triple hits the chain.

## Why completing the chain is impossible

Suppose these positive sets come from bases in the union of four
covers, extending $A,B,C$ and a fourth cover containing the root.
The argument applies to every realization of the specified Gram entries.
Take a sum-zero combination $q$ of the $q_i$ with coefficient vector
of norm one. Its squared norm is 116 and its squared projection onto
each $S_l$ is $29\cdot13/4$. Thus the remaining rays completing
each $S_l$ must carry squared weight $87/4$ on $q$.

A filler shared by $S_l,S_m$ for $l<m$ must miss all their positive
rays. Their union contains every $B,C$ group in the fully specified
list at position $m$. That list spans $q$, so the shared filler
has zero weight. Consequently the 28 residual weights use disjoint
positive contributions. Their sum $28\cdot87/4=609$ exceeds even
the total $4\cdot116=464$ on all four covers, a contradiction.
