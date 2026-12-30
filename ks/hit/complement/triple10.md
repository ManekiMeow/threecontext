# A complementary pair in dimension ten

Suppose four disjoint covers of size $d\le10$ and six additional
rows of size $d$ are represented by rank-$r$ projections in dimension
$dr$. The projections within each cover and each row are mutually
orthogonal. Two vertices are in contact when their projections have
nonzero product. Suppose no transversal of vertices in pairwise
contact hits the six rows. Then **two vertices in contact carry
complementary triples of labels**. This includes ordinary rays in
dimension ten.

The [six-row argument](../sixgap.md) gives at least one triple
membership and excludes higher memberships. Suppose no two triply
used vertices are in contact. Write $\operatorname{tr}$ for the
ordinary trace divided by $r$. Write $O,L,D,T$ for the sums of projections at vertices
carrying zero, one, two or three labels. Then $T$ is a projection,
$t=\operatorname{tr} T$ is an integer from 1 to 10, and
$$
 D=2I+O-2T,\qquad L=2I+T-2O.
$$

## The projection onto the span of the omitted vertices

Fix a triply used vertex $x$, put $W=P_x$, and retain the vertices
in the three other covers in contact with $x$. In each cover group
these by membership count 0, 1 or 2. Let $B,S,H$ be the sums of
projections for those three counts across the three covers. The set
counted by $H$ is orthogonal since any two pairs among three labels
intersect. We have
$$
 (O-B)W=(L-S)W=(D-H)W=0,\qquad BW=HW.
$$
Here $TW=W$ gives $DW=OW$. It follows that
$WO^2W=WH^2W=WHW=WOW$, hence
$\operatorname{tr} T(O^2-O)=0$ by summing over all $x$.

Since $0\preceq O\preceq I+T/2$, we have
$O(I-T/3)O\preceq O$ by conjugating by $(I+T/2)^{-1/2}$ and squaring
the resulting positive contraction.
Let $P$ project onto the span of the ranges of all omitted
projections. Its rank is at most the sum of their ranks. Thus
$$
 \operatorname{tr}P\le\operatorname{tr}O,\qquad
 0\preceq O\preceq 3P/2 .
$$
We use this single extra projection for every choice of $x$.

## The double groups

Here is the $3/7$ argument from the [dimension-nine proof](../triple.md)
in arbitrary rank. For a retained doubly used vertex $y$ let $j$ be the
label still missing after choosing $x,y$. The common neighbours of
$x,y$ in the two remaining covers can carry only $j$ or no label. Call
the two sums of their projections $U,V$ respectively. Then $U$ is a
projection and $UV=0$, since contact between such neighbours would
give the desired transversal. Since $V\preceq O\preceq 3I/2$,
$A=U+2V/3$ is a positive contraction. Expanding in row $j$ and then
in the two remaining covers gives
$$
 WUP_y=WVP_y=WP_y.
$$
Consequently $\|WP_y\|=3\|W(2A-I)P_y\|/7\le3/7$, with operator
norms. Thus $\operatorname{tr}(WP_y)\le9/49$ by summing the squares
of at most $r$ singular values and dividing by $r$.

## Averaging the rooted tests

The verifier [check.py](check.py) uses the following positive
contractions as letters.

* $W$, $I-P$, $(O-B)/2$, $T-W$, numbered 0 through 3.
* The nine retained groups, ordered by cover and then membership count.

Average the real trace of words of length up to four over all $t$
choices of $x$ and all permutations of the three other covers. Write
$\tau$ for that average. For every word $Y$ of length at most three
in $O,T,P$ we have
$$
 \tau(TY)=t\,\tau(WY).
$$
Indeed $Y$ is independent of the choice of $x$. This is the reason
for keeping separate tests for each value of $t$.

All letters except $(O-B)/2$ are projections. The letter $I-P$
annihilates every omitted group and $(O-B)/2$. The letter $W$
annihilates $(O-B)/2$ and $T-W$. Two different retained groups within
a cover or two distinct retained double groups are orthogonal. A
triple of distinct retained groups whose counts sum to at least three
has zero product trace. A nonzero summand would give a transversal
through $x$ hitting all six rows. For each retained double group $A$,
$\tau(A)\ge 5\tau(WA)$ by the preceding bound. Every retained cover sum $M$ satisfies $WM=W$. The
verifier multiplies this equation and the displayed local equations
involving $W$ by up to two letters before taking traces.

Use Gram matrices with entries $\tau(QXRY)$ for letters $X,Y$
including the identity. For positive exterior operators $Q,R$ these
are real Gram matrices of $Q^{1/2} X R^{1/2}$, averaged over the
choices above. The exterior operators are the letters, $I$,
$3P-2O$, $I-M,M-W$ for a retained cover, $H,I-H$, and
$$
 3I-2B-S,\quad 3I-2H-S,\quad I-(O-B)/2,\quad I-(T-W),
 \quad I-T,\quad 2I-T,\quad L-S,D-H,L,D,O .
$$
The first operator in this display dominates $I-T$ by the formula
for $L$. The second is the sum of the three complements of the
retained missing rows.

The remaining scalar inequalities have the following justifications.

* The normalized dimension is at most ten and $\tau(W)=1$.
* For $A$ among $O-B,L-S,D-H,O,L,D,T$,
  $\operatorname{tr}(A^2-A)\ge0$ by expansion over distinct vertices, and
  $\operatorname{tr} A(A-I)^2\ge0$ by positivity.
* $\operatorname{tr}(10TOT-jT)^2\ge0$ for $3\le j\le13$.
* $3O-3O^2+OTO\succeq0$ as above. Its trace against any positive
  test operator is nonnegative. The tests are $I,O,T,B,S,H,L-S,D-H,
  O-B,W,T-W,I-T$.
* Any four-letter word with a repeated opposite letter has nonnegative
  trace since $\operatorname{tr}(XYXZ)$ is a trace of a product of
  two positive operators $XYX,Z$.

Run `python3 -I check.py`. For each $t$, the verifier forms an integer
linear combination of equalities plus nonnegative integer combinations
of inequalities and sums of squares from the Gram matrices. It checks
that the coefficient of $\tau(W)$ plus ten times the sum of the
absolute values of all other coefficients is strictly negative. This
contradicts nonnegativity because every remaining moment is bounded in
absolute value by ten. The optional [generator](build.py) only searches
for witnesses.
