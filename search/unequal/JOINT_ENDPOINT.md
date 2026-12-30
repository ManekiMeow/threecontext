# Coupling both endpoints to all witnesses of a missing pair

[Conditions](joint_endpoint.py) · [Control](control_endpoint.py) · [Application](JOINT_LOW.md#including-both-endpoints)

Use any positive three-context GHZ realization and any triangle-free
extension. There is no degree or maximality assumption. Use physical
order $(A,B,C)$ of sizes $(a,b,c)$, with state-weighted vectors
$f_x$ summing to the unit state $\psi$, and real inner products
(or real parts over the complexes). Write $P_B$ for projection onto
the span of $B$, $P_i$ for a single event and $S_B(x)$ for the sum of
$f_i$ over $B$-neighbors of $x$.

## Balance equations

For each root degree $d=(d_B,d_C)$ consider the five marks
$$
1,\quad p_x,\quad \|S_B(x)\|^2,\quad \|S_C(x)\|^2,
\quad \|P_C f_x\|^2 .
$$
For each mark $M$ use
$$
 d_B\sum_{x\in A:\ d(x)=d} M(x)=
 \sum_{x\in A:\ d(x)=d}\ \sum_{i\in N_B(x)}M(x).
$$
Evaluate the left with two distinct marks in $A$, averaging out
the unused mark, and the right with an edge between $A,B$. In the
right-hand table projection onto $C$ is available. The mass of a
neighbor list equals its inner product with the state. In the
normalized pair tables the factors are $d_B$ and $b$ respectively
since both sides have already been divided by $a$. The first
coordinate uses the profile frequency, the others use the inner
products scaled by ten. Include the order exchanging $B,C$ also.

These elementary identities matter numerically. In the
[matched and projected trials](JOINT_LOW.md#result-of-the-matched-test)
the largest raw errors in the third identity were about $.01620$
and $.01675$ respectively. Both occurred at $(a,b,c)=(10,11,10)$,
$d=(4,3)$. In the [first sixes test](JOINT_SIX.md#first-attempt-and-the-model-with-witnesses)
that error was about $.02357$. These numbers describe the saved trial
points. They are not lower bounds on achievable errors.

## Common-witness Gram matrix

For each missing pair $i\in B,v\in C$ let
$W=N_A(i)\cap N_A(v)$. Supply two columns for each degree label
of $B$, equal to $(\psi,f_i)$ at the label of $i$ and zero otherwise.
Use two analogous columns for each label of $C$. For each degree
label of $A$ supply ten columns by summing
$$
  \psi,\ f_x,\ S_B(x),\ S_C(x),\ P_B f_x,\ P_C f_x,
  \ f_i,\ f_v,\ P_i f_x,\ P_v f_x
$$
over **all** $x\in W$ with that label. Take ten times the sum over
missing pairs of the Gram matrix of this list. It is positive
semidefinite. Degrees for each endpoint are ordered with the
degree to $A$ first. The default groups each degree pair by its two
indicators for degree two. The full form keeps every degree pair.

All entries follow from existing two-mark data.

* Two endpoint columns use the missing-pair profile with factor $bc$.
* For a $B$ endpoint against a witness, fix an edge $x,i$ with
  factor $ab$. Every $v\in N_C(x)$ misses $i$ by triangle freedom.
  Sum the ten witness columns over $v$. Columns independent of $v$
  gain a factor $d_C(x)$, and the two varying columns become $S_C(x)$
  and $P_C f_x$. Pair against $\psi$ or $f_i$. A projection onto $B$
  can be removed in either pairing since these vectors lie in the
  span of $B$. The pairing of $f_i$ with $P_C f_x$ vanishes by
  triangle freedom. Exchange $B,C$ for the other endpoint.
* For two witnesses $x,y$ sum over the Cartesian product of their
  two neighbor intersections, with factor $a(a-1)$ for distinct
  $x,y$ and $a$ for $x=y$. The latter uses a dummy second mark in
  $A$. Each varying column is summed over its own intersection.
  When both factors depend on the same endpoint, orthogonality of
  distinct events in its context makes the product of those sums
  correct. For an endpoint on which neither column depends, multiply
  by the size of its intersection instead. These computations use
  only cell sums and projections from the two-root tables.

No assertion about a triple distribution is required. The construction
uses a different sum from [the earlier witness inequalities](JOINT_TRIPLES_WITNESS.md),
which test excess witness counts with a single additional mark.

## Checks

Run `python3 -B -S control_endpoint.py`. The control computes the
products directly by summing individual witness vectors, including
the two one-event projections. Across four choices of degree grouping,
the test compares 56,912 integer entries and checks 275 balance
equations. It checks positivity of 48 matrices on H33, an asymmetric
variant and a further refinement. The additional 12 matrices use a
formal indefinite Hermitian example of sizes $(10,10,11)$ including
a contact with zero amplitude. These last comparisons check identities
only. Numerical diagnostics use `joint_trial.py` with the corresponding
model and saved proposal.
