# Through one ray, with the perpendicular groups included

**Theorem (computer-assisted).** Given four disjoint bases in complex
dimension $d\le10$, a pairwise nonorthogonal transversal can pass through
**any prescribed ray and hit any two further contained bases**.
For $d\le7$ it can also hit **any three** further bases. With the
starting ray free, it can hit **any five**. The assertions hold also for
rank-$r$ projections in dimension $dr$, with contact defined by nonzero
product. In the first assertion the further bases can be arbitrary
rows of $d$ mutually orthogonal projections from the four covers.

For the first assertion we obtain a quantitative lower bound. Let $G$
prescribe orthogonality on four disjoint cliques of size $d$. It need only
specify some of the zeros. Fix a vertex and $k$ further $d$-cliques
missing it. A transversal must choose one vertex per cover avoiding all
prescribed edges. If no transversal through the vertex hits all $k$
cliques, any assignment of rank-$r$ projections in dimension $D$
satisfying the prescriptions obeys
$$
 \boxed{\quad \frac D r>d+\frac{h-d}{1+a+(3+k)h}\quad}
 \qquad
 \begin{array}{c|cc}
 k & h & a\\ \hline
 1 & 63/5 & 0\\
 2 & 83/8 & 3\\
 3 & 15/2 & 3
 \end{array}
$$
In particular at $d=10,k=2$ one needs $D/r>10+1/149$.
For ordinary rays this means at least eleven dimensions.
At $d=7,k=3$ one needs $D/r>7+1/98$.
The [earlier bound](README.md) with $h=81/10$ at two cliques counted
only the neighbours of the specified vertex. In this proof, the rest
of the two cliques must also fit in the available dimension.

The [one-clique refinement](degree.md) gives
$D/r>d+(157-12d)/640$, extending the one-clique conclusion
through dimension thirteen at arbitrary common rank.

A [second set of certificates](degree.md) trades dimension for the
number of neighbours of the root. The same checker verifies both sets.

## A common subspace

Write $s=D-dr\ge0$. Every row, meaning a cover or additional clique,
has an unused projection of rank $s$. Take $W$ to project onto the
intersection of the range of the specified vertex with the spans of
the **three other covers and the $k$ additional rows**. Then
$$
 q=\operatorname{rank}W\ge r-(3+k)s.
$$
Assume $d\le h$ and that the claimed inequality fails. For $d>h$
it follows from $D\ge dr$. Under the assumption, $q>0$ and
$$
 T+a g=\frac{D+a s}{q}\le h,\qquad
 T=\frac{D}{q},\quad g=\frac{s}{q}.
$$
Indeed $(1+a+(3+k)h)s\le(h-d)r$. Normalize traces by
$\tau=\operatorname{tr}/q$.

Retain the vertices in the three other covers with $WP_v\ne0$.
The sum of their projections in each of the $3+k$ rows acts as the
identity on the range of $W$. Every retained vertex avoids the
prescribed edges to the root. When counting a prescribed row we retain
the vertex in exactly the same way as in its cover.

## Why keep the other vertices?

Group the retained vertices by cover and by their exact subset of
additional memberships. Each group gives one projection, the sum
of its vertex projections. Now also keep these **hidden groups**.

* For each of the four covers and each additional row, group the
  unretained vertices of that cover belonging to just that row.
* For each subset of at least two additional rows, group all unretained
  vertices having exactly those memberships, regardless of cover. Each
  group gives one projection since its members share a row. Any two
  of these groups are orthogonal since two subsets of size at least
  two among at most three labels have nonempty intersection.

We make no orthogonality deduction from the covers of these last groups.
All hidden projections are perpendicular to $W$. For groups with known
covers, two different groups in the same cover are orthogonal. Different
groups sharing an additional membership are orthogonal. In particular
the groups of **each full additional row** sum to a projection of trace
$dr/q=T-g$. This is where the proof uses the unretained groups. No
orthogonality is inferred between the hidden parts of two different rows
unless it follows by these rules.

## Trace constraints

The [verifier](hidden.py) uses the following real linear conditions on
real parts of cyclic trace moments of length up to four.

1. Delete identities and adjacent repeats, including across the join.
   A product with adjacent orthogonal factors vanishes. The trace of
   a product of **three distinct retained groups** whose memberships
   cover all $k$ additional rows vanishes. Indeed a nonzero summand
   would give three pairwise contacting vertices from different covers,
   each in contact with the root. No such restriction is applied to a
   triangle containing a hidden group.
2. If $B$ is a retained row sum, impose $\tau(W(I-B)XY)=0$ for
   $X,Y$ any letters, including $I,W$. For each retained group $P$
   carrying all $k$ memberships impose $\tau(P)\ge9\tau(WP)$.
   To see the latter, fix a vertex $y$ of the group and any unit
   $u$ in the range of $W$. If $P_yu$ is nonzero, set
   $v=P_yu/\|P_yu\|$. In the two remaining covers take the common
   neighbours of $W$ and $y$, defined by nonzero products. These are
   mutually orthogonal or a forbidden transversal exists. Their sum
   projection $R$ satisfies $\langle u,Rv\rangle=2\langle u,v\rangle$
   by expanding $u$ in the two covers. Thus
   $3\|P_yu\|=|\langle u,(2R-I)v\rangle|\le1$.
   Consequently $\operatorname{tr}(WP_y)\le r/9$, giving the claim.
3. For exterior projections $Q,R$, use the positive semidefinite
   matrix with entries $\operatorname{Re}\tau(QXRY)$, a Gram matrix
   of $QXR$. The exterior projections are the letters, $I-B,B-W$,
   the complements of all groups with a given known cover summed
   together, and the unused projections of the additional rows.
   Middle letters $X,Y$ range over the individual groups, $I,W$.
   It suffices to take any principal submatrix. A moment with a
   repeated opposite letter in a four-letter word is nonnegative,
   since $\operatorname{tr}(P X P Y)$ is the trace of the product
   of two positive semidefinite operators.
4. Reverse trace words and average over permuting the other three
   covers and the additional rows. This preserves all constraints.
   No symmetry of the input is assumed. The unused projection in the
   first full additional row has normalized trace $g$, the same in
   each row, so the final inequality is $h\tau(W)-T-ag\ge0$.

## Exact verification

Run `python3 -I ks/hit/hidden.py` from the repository root.
The script adds integer multiples of equalities, nonnegative integer
multiples of inequalities and integer quadratic forms in the Gram
matrices. Writing the result $A\tau(W)+\sum c_i z_i$, one must have
$A+\lceil h\rceil\sum |c_i|\ge0$, since $\tau(W)=1$ and every remaining
moment is bounded in absolute value by $T\le h$.

| $k$ | Moments | Gram matrices | Computed integer upper bound |
|---:|---:|---:|---:|
| 1 | 60 | 112 | $-3964014559812186511$ |
| 2 | 231 | 172 | $-151447397292181663$ |
| 3 | 655 | 231 | $-895599185501202987$ |

All three upper bounds contradict the required nonnegativity. The optional
[search program](build_hidden.py) uses numerical optimization to find
integer witnesses. The verifier uses the Python standard library alone.

## Five further bases and the KS bound

See also the [uniform gap for five prescribed rows](fivegap.md).

Take $D=dr$ and $d\le10$. If a specified row contains the root, remove
it and pad the remaining list to length two with other cover rows,
which every transversal hits. For a list of five further bases, a vertex
belonging to at least three allows us to choose it as the root and hit
the rest. Otherwise [the five-row identity and test five108](five.md)
already give the result, including for arbitrary rank. In a prescribed
graph, any actual contact of projections also avoids a prescribed edge.

Thus a four-cover uncolourable graph in this range requires **at least
six independent additional basis rows** to allow a realization in
dimension $dr$. As in Corollary 5.29 of [the results](../../RESULTS.md),
subtract the constant vector $\mathbf1/d$ from a transversal indicator.
Annihilation of generators implies annihilation of all rows. At $d=10$
the forty projectors must therefore span a real space of dimension at
most $40-3-6=31$. This is a necessary condition. It leaves the general
dimension-ten question open.
