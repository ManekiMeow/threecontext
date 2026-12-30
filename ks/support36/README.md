# Six specified bases at support three

**Proposition (computer-assisted).** Suppose $G$ prescribes
orthogonality on four disjoint cliques of size $d$ and has a rank-$r$
representation in dimension $D$ with $D/r<d+1/9$. Let $x$ have at
most three allowed contacts in another cover. If no transversal
through $x$ avoiding prescribed edges hits six specified $d$-cliques,
then the only possible lists of omission masks up to permutations
are
$$
 135777,\qquad 357777.
$$
The digits encode subsets of three coordinates by their bit masks.
In particular $x$ must have exactly three allowed contacts in that
cover, one absent from all six rows. At least three of the six rows
omit all three contacts. The two remaining patterns are necessary
conditions only.

Use the notation of [the five-row test](../support35/README.md).
All specified rows are necessary by that theorem. Pad any missing
$A$ contacts with zero projections **assigned to all six rows**.
No actual type uses a padding coordinate, so this assignment
preserves the expansions. Each omission mask remains nonempty
by necessity of each row. Neither displayed pattern has an index
absent from every omission mask, so the final list excludes every
case involving padding.

Choose a unit vector $w$ in the root in the spans of $A,B,C$ and
the six target rows, which costs at most $9(D-dr)$ dimensions.
Instead of recording exact membership masks in the types, group
equal omission masks. For each distinct mask $I$ let $k_I$ count
its occurrences. A type $t$ in $B,C$ specifies the nonempty set
$s_t$ of allowed $A$ contacts and the counts $m_t(I)$ of rows with
that mask containing the vertex. If $m_t(I)>0$ then $s_t\subseteq I$.

Opposite types $t,u$ with $m_t(I)+m_u(I)>k_I$ for any $I$ are
orthogonal by shared membership. They are also orthogonal if some
$i\in s_t\cap s_u$ satisfies $m_t(I)+m_u(I)=k_I$ for every $I$
containing $i$. Indeed any contacting pair would have disjoint
memberships and so would hit all six rows together with $a_i,x$.

## Two forms of the equations

Use the same two Gram matrices as in the five-row test. In the
usual version of the six-row test, add the row equations for each
mask $I$ to obtain
$$
 k_I\sum_{i\in I}q_i=\sum_t m_t(I)(b_t+c_t).
$$
For the patterns `133557`, `133577`, `337777`, `377777` we use
instead the following threshold equations, for each
$h=1,\ldots,k_I$.
$$
 \sum_{i\in I}q_i=
 \sum_{t:m_t(I)\ge h} b_t+
 \sum_{t:m_t(I)\ge k_I+1-h} c_t.
$$
Indeed, the two sets on the right are mutually orthogonal by
shared membership. Their sum $y_h$ is the orthogonal projection of
$z=\sum_{i\in I}q_i$ onto the indicated types, since all their
members have support within $I$. Adding over $h$ gives
$\sum_h y_h=k_I z$ by the usual equation. Taking the inner product
with $z$ shows every projection has full norm, as claimed.

The [integer checker](check.py) takes the inner products of these
equations with each $b_t$ and each $q_i$, averaged over $B,C$.
There are 196 mask patterns and 194 exclusions by the same
integer residual check as before. Run `python3 -I check.py` here to
verify them. The generator `build.py` is optional.
