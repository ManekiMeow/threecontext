# A dimension gap from at most four contacts in one cover

**Theorem (computer-assisted).** Let $G$ prescribe orthogonality on
four disjoint cliques of size $d$. Suppose a vertex $x$ has at most
four allowed contacts in another cover, and no transversal through
$x$ avoiding prescribed edges hits three specified $d$-cliques.
For rank-$r$ projections in dimension $D$ satisfying the prescriptions,
$$
 \boxed{\frac Dr\ge d+\frac1{15}} .
$$
This holds in every dimension and permits extra orthogonalities. It
also applies with fewer than three cliques by repeating cover rows.
In particular it strengthens [the degree estimate](../hit/degree.md)
at three cliques and at most fourteen allowed neighbours in total.

We use the [twenty test vectors and the same 65 integer certificates](README.md).
It suffices to control certain linear combinations of the probes.
These are determined by the coefficients in the integer certificates.

## Choosing the state

Write $s=D-dr$. Use $A,B,C$ for the three other covers with at most
four allowed contacts in $A$, and $D_0$ for the cover of $x$.
If there are no allowed contacts in $A$, then $P_x$ is perpendicular
to its entire span, so $s\ge r$. Otherwise discard specified rows
containing $x$ or all its allowed contacts in $A$. Every transversal
through $x$ already hits these. Pad the list with copies of $B$.
Use the remaining three rows $T_l$ and the same nonempty omission
sets $I_l$ as in the original test, using zero projections for any
unused positions in $A$.

First restrict $u\in\operatorname{ran}P_x$ to the spans of
$A,B,C,T_1,T_2,T_3$. This loses at most $6s$ dimensions. Classify
vertices of $B,C$ by their allowed contacts with $x$ and the chosen
vertices of $A$ and by membership in the $T_l$. Put those missing
$x$ or missing all the chosen vertices of $A$ in the zero-weight
groups. They satisfy $P_v u=0$ throughout the restricted space,
in the latter case by expanding $u$ in $A$. Use the other vertices
as positive types, allowing their actual weight to be zero.
All forbidden products between opposite types vanish by the graph
hypothesis. This grouping is fixed independently of $u$.

Write $q_i,\beta_m,\gamma_m$ for the twenty probes, now linear
maps applied to $u$. Put $h=\sum_i q_i$. Throughout the restricted
space we already have
$$
 h=u=\sum_m\beta_m=\sum_m\gamma_m,\qquad
 \sum_{i\in I_l}q_i=\sum_{m\ni l}(\beta_m+\gamma_m) .
$$
The three last identities come from expansion in the specified rows.

## Only the three additional rows can have errors

Complete each cover by adjoining the projection onto its unused space.
These four additional projections miss $u$ and have empty membership.
Thus each can be absorbed into the corresponding zero-weight group of
empty membership. In particular for $B,C$ the zero-weight group of
empty membership may see every $q_i$ and every membership sum from
the opposite cover that has any positive type. Its own membership sums
project to zero. No new positive type or forbidden product is introduced.

All identities and positive semidefinite conditions of the
[original test](check.py) now hold, except possibly the comparisons
with the three additional rows. The root projection in $D_0$ is allowed
arbitrary rank by its unrestricted positive semidefinite block. The
Gram blocks for the sums and differences of type vectors hold since
the completed covers resolve the identity. All scalar variables still
have absolute value at most one by the unit-norm bounds before averaging.

For row $T_l$ let $J_l$ project onto its unused space and let $S_l$
be the real Gram matrix of the twenty vectors $J_l v_i$, where $v_i$
run over the probes. We have
$$
 S_l\succeq0,\qquad \operatorname{tr}S_l\le3,
$$
since the three families $q,\beta,\gamma$ each consist of mutually
orthogonal vectors summing to $u$. Its range lies in a fixed real
subspace $W_l$ of coefficient lists $(q,\beta,\gamma)$ given by
the following linear conditions, now applied to scalar coordinates.

* All three totals are zero and the three row identities still hold.
* The entries $q_i$ with $i\notin I_l$ vanish, as do
  $\beta_m,\gamma_m$ whenever $l\in m$.

Indeed these are the linear identities on the vectors $J_l v_i$.
The dimension is $|I_l|+3$. Use all but one of the $q_i$ on $I_l$,
the three nonempty $\beta$ masks avoiding $l$, and the double
$\gamma$ mask avoiding $l$ as free entries. The two other singleton
$\gamma$ entries follow from the other two row identities, and the
remaining entries follow from the totals.

## Quadratic forms from the integer certificates

Use the certificate notation of the [three-basis test](README.md).
Write $\varepsilon=\sum_k |r_k|$ for the absolute residual sum and
$M=-y^Tb-\varepsilon>0$ for its margin. Here $r_k$ denotes a
residual coefficient, unrelated to the common projector rank.
An equation comparing entry $ij$ of the row $T_l$ to the cover $B$
uses the row minus the cover. It acquires an error $-(S_l)_{ij}$,
averaged over the permutations of the test. The total weighted
error is therefore
$$
 \sum_l \operatorname{tr}(K_l S_l)
$$
where $K_l$ are real symmetric matrices. Precisely, for each such
equation with multiplier $y_a$, and each of the $g$ symmetries
sending $(l,i,j)$ to $(l',i',j')$, add
$$
 -\frac{y_a}{2g}(e_{i'}e_{j'}^T+e_{j'}e_{i'}^T)
$$
to $K_{l'}$. Use only the first occurrence of an equation retained
by the original checker. This formula acts on the matrices $S_l$
**before** averaging, so it remains valid even when the restrictions
we now impose on $u$ do not preserve the symmetries.

For each $l$ let $p_l$ be the number of positive eigenvalues of
the form $K_l-(M/10)I$ restricted to $W_l$. Run
`python3 -I gap.py` in this directory. The [verifier](gap.py)
replays all 65 integer certificates and checks
$$
 p_1+p_2+p_3\le9
$$
in every case. It uses the above integer basis of $W_l$ and
symmetric elimination with rational pivots after multiplying
the form by $20g$.

For each of those positive eigendirections $a$ within $W_l$,
require $J_l\sum_i a_i v_i=0$. Each condition on the original
complex domain costs at most $s$ dimensions. If $r>15s$, a unit
state remains after the initial six restrictions and these at most
nine more. Now $S_l$ is supported on the nonpositive space of the
restricted form and hence the total error is at most
$$
 (M/10)\sum_l\operatorname{tr} S_l\le9M/10.
$$
But evaluating the original certificate at the averaged scalar
variables gives
$$
 -\varepsilon\le r^T v\le y^T b+9M/10=-\varepsilon-M/10,
$$
which is impossible. This proves the claimed gap.
