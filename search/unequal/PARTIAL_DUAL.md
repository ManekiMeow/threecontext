# A single witness for many completions of a partial incidence matrix

Let $A,B$ be two tens in a positive three-context GHZ realization. Their probabilities satisfy $|10p-1|\le 1/D$. The size and probabilities of the third context $C$ are arbitrary. Suppose the $A,B$ edges of a triangle-free extension include $R$ and are contained in $T$. Only required incidences in $R$ and possible incidences in $T$ will be used.

A witness is a symmetric integer matrix $M$ indexed by the twenty events, satisfying

* $M_{ab}=0$ for every $(a,b)\in T$,
* $D\operatorname{tr}M+\sum_i|M_{ii}|<0$,
* $M$ is positive semidefinite on vectors with zero sums separately on both sides,
* for every rectangle $U\times V$ disjoint from $R$, with both sides nonempty, $M$ is positive semidefinite on vectors supported in $U\cup V$ with equal sums on the two sides.

**Proof.** Let $G$ be the Gram matrix of the state-weighted vectors of $A$ and $B$. Each side sums to the state. Within each side the vectors are orthogonal, and outside $T$ cross products vanish. Hence
$$
\operatorname{tr}(MG)=\sum_i p_i M_{ii}
\le \frac{D\operatorname{tr}M+\sum_i|M_{ii}|}{10D}<0.
$$
Split each event vector into its components on the orthogonal rays in $C$ and the remaining component orthogonal to the span of $C$. The coordinates of the latter sum to zero separately on each side. Each coordinate along one of the rays has equal sums. Its support gives a rectangle disjoint from $R$ by triangle freedom, or it has zero sums when one side is empty. Every contribution to the trace is therefore nonnegative. For complex coordinates apply the same bound to real and imaginary parts. This contradiction works simultaneously for every incidence pattern between $R$ and $T$.

## Integer checks

[partial_dual.py](partial_dual.py) accepts $R,T$ as ten sets of column indices. The optional fourth argument of `verify` is the denominator $D$, default $50000$. The checker uses the difference basis against one fixed coordinate per side for the separate zero-sum subspace. For the other spaces it is enough to test maximal rectangles. Their right sets $V$ are complements of unions of rows of $R$, and their left sets $U$ consist of the rows disjoint from $V$. Fixing $i\in U$, a basis consists of $e_j-e_i$ for the other $j\in U$ and $e_i+e_k$ for $k\in V$. Positive leading pivots are tested by [integer elimination](four_cycle.py).

This is the [zero-rectangle argument](FOUR_CYCLE.md#exact-certificates) with a free diagonal. For known exact incidences one can use a zero diagonal and a negative entry on all edges. For a contact allowed but not required, its singleton rectangle must also pass the positivity test. Moving the negative bound to the weighted diagonal allows the witness to handle such contacts. Optional generation solves for diagonal sums $-10$ on both sides with an identity margin in the subspace tests. The exact verifier only uses the four displayed requirements, with strict positivity on the tested subspaces.
