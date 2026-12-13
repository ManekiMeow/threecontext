# A winding bound for selecting one of each pair

This test uses $x=1$. It does not require five survivors. For each
surviving required basis, discard one of its three choices, arbitrarily.
Take its two remaining choices as a pair. Include also the pairs of
alternatives in every required basis at a pole away from $x$, as
in [§12](rooted-bases.md). The members of a pair are orthogonal.
Pairs can share rays. All their members are nonhorizontal, different
from $x$, and are oriented towards $x$.

If these pairs have an independent transversal then so do the
original bases, by adjoining $x$. Discarding a choice just means
that we do not rely on that occurrence to meet its basis.

## The projective circle

Use unit horizontal directions $r_v$ and positive heights $H_v$,
representing a ray by $r_v+H_v x$. For a pair $i=(v,\bar v)$ put
$$
 d_i=\pi-\angle(r_v,r_{\bar v}),\qquad
 c_i=\cos d_i=H_vH_{\bar v}.
$$
Thus $0\le d_i<\pi/2$, with $d_i=0$ for pairs at poles.
On the projective circle of circumference $\pi$, the two lines
are joined by a short arc of length $d_i$.

For any nonempty subfamily $J$ cut that circle at **all distinct
endpoint lines of its pairs**. Let $P_J$ be the product of the
cosines of the resulting gaps, set to zero if any gap is at
least $\pi/2$. Write
$$
 C_J=\prod_{i\in J} c_i,\qquad T_J=P_J/C_J^2 .
$$
Extra cuts can only increase $P_J$, by the cosine addition
formula. In particular $T_J$ is nondecreasing under inclusion.

**Theorem 77.1.** If the pair problem is insoluble there is a
nonempty $J$ containing a pair with $d_i>0$ such that, for
**every** endpoint $v$ of every $i\in J$,
$$
 T_J^{-1/2}\le H_v\le c_i T_J^{1/2}.
$$
Consequently $T_J\ge\max_{i\in J}\sec d_i$. In a KS set this
must hold for **every** way of dropping a choice in each survivor,
possibly with different $J$.

## Proof

Use a separate Boolean variable for each pair, with its two
members as complementary literals. Between different variables
forbid choosing perpendicular rays. Even if a ray is repeated,
these clauses ensure consistent selections, since its mate
in any other pair is perpendicular to it.

An implication $v\to w$ means $v\perp\bar w$. By the 2-SAT
criterion an insoluble system has a strongly connected component
containing both literals of a variable. It is closed under taking
complements by contraposition. Let $J$ be its variables.

Fix a literal $v$ of pair $q$ in this component and take a simple
directed path from $v$ to $\bar v$. View each implication as a
contact followed by passage across a pair. Stop at the last
contact, which returns to $v$. Thus the walk starts and ends at
the **same** ray. It uses $m$ contacts and $m-1$ internal pair
passages. Let $n_i$ count passages in pair $i$. Simplicity gives
$n_q=0$ and $n_i\in\{0,1,2\}$. A pair visited twice may not be
treated as a single factor.

For each contact let $\beta_e$ be the short projective arc length
between its endpoint lines. Multiplying the contact equations gives
$$
 \prod_e\cos\beta_e=H_v^2\prod_i c_i^{n_i}.
$$
Every step, contact or pair passage, is between rays of negative
horizontal dot product. Following the short arcs on the projective
circle thus lifts to alternating signs of the actual horizontal
directions. The odd number $2m-1$ of steps returns to the negative
of the initial direction. Hence the walk has **odd winding** and
covers each open gap an odd number of times, counting both senses.
All gaps must be shorter than $\pi/2$.

Subdivide the contact arcs at the cuts, increasing their cosine
product weakly. For each $i$ let $A_i$ be the product on the gaps
of its short pair arc, so $A_i\ge c_i$. Every gap missed by the
contacts is covered by some pair with $n_i=1$, since two visits
cover its whole pair arc twice. Therefore
$$
 H_v^2\prod_i c_i^{n_i}\ \le\
 \frac{P_J}{\prod_{i:n_i=1} A_i}.
$$
Overlapping pair arcs are harmless since dividing out a factor
more than once only weakens the bound. Each $i\ne q$ now costs
a denominator of $1$, $c_i A_i$ or $c_i^2$, all at least
$c_i^2$. This gives $H_v^2\le c_q^2 T_J$. Use the bound for
$\bar v$ and $H_v H_{\bar v}=c_q$ to get the lower bound.
If all $d_i=0$, then $T_J=P_J<1$, impossible.

## Applying the test

One may start with the whole list, discard a pair if either
endpoint violates a bound, and recompute $T$ on the shorter
list. Monotonicity guarantees that no pair of the contradictory
component is lost. If only pole pairs remain, an independent
transversal exists. The test also works with upper bounds on $P$
from a finer partition.

The use of a projective **circle** is specific to the reals in
dimension three. The argument gives a sufficient test for a
colouring. Passing its necessary inequalities is not a certificate
of noncolourability.
