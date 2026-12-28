# A four-regular pair has at most three exceptional pairs per side

Assume the [four-regular setting](REGULAR_BUDGET.md) over either field,
with arbitrary probabilities, dimension and third-context size. We
exclude $D=4,5$ by a local matrix-moment argument. This uses only
the exceptional pairs and a few individual codegrees, without
listing possible bipartite supports.

## At most two exceptions outside the omitted row

Keep the side and omitted index $i$ from the spectral budget, so
$\sum_{j\ne i}(\sqrt M)_{jj}\ge27/2$. Suppose $D=4$ or $5$. By the
local count $d_i\le4$. We claim $d_i\ge D-2$.

Otherwise at least three exceptional pairs remain outside $i$.
For $D=4,5$ take $u=2.886,2.938$ respectively by the eigenvalue
bound, and take $r=3/2$. Use $K=g(M)-g(1)J/10$ as before. By
substitution $g(1)>.056$ and $\sum_{j\ne i}K_{jj}<.0962$.
Three disjoint exceptional pairs contribute at least $12g(1)/5$.
Two adjacent ones with ordinary outer pair contribute more than
$.097$ by the same tangent at $16/25$.

If there is a triangle of exceptional pairs, the three off-diagonal
entries $\pm3/2$ of its principal submatrix have positive product.
Otherwise one can sign the coordinates to make them all negative,
contradicting positive semidefiniteness. After signing to make them
positive the principal submatrix has eigenvalue one twice. These two
directions together have mass at most $3/10-1/30=4/15$ on the
constants, since the remaining direction has entries
$\pm1/\sqrt3$ on three positions. Thus by the tangent at one the
trace contribution is at least $26g(1)/15>.0962$. All alternatives
are impossible.

## A four-moment test

Write $P=I-J/10$ and $T=\sqrt M/3$. For $l=0,\ldots,4$ let
$$
X_l=10PT^lP.
$$
Restrict to a set of marked rows including $i$. Use also the five
scalar moments given by summing the diagonals on all unmarked rows.
For either list $Y_l$ require
$$
[Y_{a+b}]_{a,b=0}^2\succeq0,\qquad
[uY_{a+b+1}-3Y_{a+b+2}]_{a,b=0}^1\succeq0.
$$
The first is a Gram matrix of columns $\sqrt{10}T^aPe_j$. The second
inserts the positive semidefinite operator $T(uI-3T)$ into the
inner products. Sums of the one-row versions give the scalar tests.
The remaining conditions are
$$
X_0=10I-J,\quad 9X_2=10M-J,\quad
81(X_4)_{jj}=84+20d_j,\qquad 3\sum_{j\ne i}(X_1)_{jj}\ge126.
$$
Use only the diagonal sums for unmarked rows. On marked pairs
$M_{jk}=h_{jk}-3/2$ for codegree $h_{jk}$. An ordinary pair need
only satisfy $|M_{jk}|\le1/2$ unless further specified.

## Marking exceptional pairs

Label the omitted vertex 0. Put $d=d_0$. Mark its $d$ exceptional
partners in order, those of codegree zero before those of codegree
three. There are at most two further exceptional pairs. Mark their
endpoints, using new consecutive labels as needed. Assign the
codegrees zero or three to these pairs. Keep the least list under
permutations preserving the two groups of partners and the group
of new labels. Discard a pattern if it would make some count
$3+a-2b$ of codegree-two partners negative, with $a,b$ counting
codegree-zero and codegree-three partners.

| $D$ | $d$ | Patterns | Integer contradictions after refinement |
|---:|---:|---:|---:|
|4|2|60|60|
|4|3|21|72|
|4|4|3|3|
|5|3|132|132|
|5|4|23|23|

For $D=d=4$ with $a=b=2$ mark also a row of codegree two with
0, which exists by the count formula. For $D=4,d=3$ we need the
following four refinements. Write a minus sign for codegree zero,
plus for three. Use $01,02,03$ in that order. The six remaining
rows have only ordinary codegrees. Mark one such row and use the
mask with bits $1,2,4,8$ for codegree two with rows $0,1,2,3$.
The table gives all masks left after the integer tests and the
required counts for the four bits.

| Signs | Fourth pair | Masks | Bit counts |
|---|---|---|---|
| $-++$ | $12-$ | 2 | 0,5,1,0 |
| $--+$ | $12+$ | 0,6,1,9 | 3,2,2,1 |
| $--+$ | $13-$ | 2,6,9,3 | 3,4,3,2 |
| $---$ | $12+$ | 1,9 | 6,1,1,2 |

Indeed, among the first three partners ordinary pairs of the same
sign have codegree two. Two disjoint-from-0 lists use four of
the same six columns, and two codegree-three partners each use
three of the same four columns. Ordinary pairs of opposite signs
have codegree one since at most one neighbor can be common.
Subtracting the internal codegree-two partners gives the displayed
bit counts.

The first and last lines cannot give the required counts. The
second line forces multiplicities $1,2,2,1$ in the indicated order.
The third forces $0,3,2,1$. Mark two rows of masks 0 and 6 on the
second line, and 6 and 3 on the third. The four-moment test excludes
both, without specifying the codegree of the two new marks with
one another.

Run `python3 -B -S regular_moment.py` for the
[integer checker](regular_moment.py) on
[four](regular_moment4.json.gz) and [five](regular_moment5.json.gz)
exceptions. The [residual rule](MODEL.md) uses coordinate bound 90,
since all $X_l$ have operator norm at most ten and the unmarked
sum contains at most nine terms. The context sizes passed to the
form container are placeholders. The test uses no event counts
in the third context. Optional regeneration uses `--generate`.
