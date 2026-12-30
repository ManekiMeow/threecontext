# Two endpoints in one context and all their common neighbors

[Generator](joint_same.py) · [Independent check](control_same.py) · [Two different contexts](JOINT_ENDPOINT.md)

This condition applies to any positive three-context GHZ realization
over either field and any triangle-free extension. No maximality or
minimality is needed. It tests, among other things, the correlations
between the common neighbors of a pair on a four-cycle. The number of
scalar coordinates is unchanged.

## Columns

Use physical order $(A,T,B)$ of sizes $(a,t,b)$. Write $f_x$ for
the state-weighted vectors, $S_D(x)$ for the sum over their neighbors
in context $D$, and $P_D$ or $P_y$ for the orthogonal projection
onto the span of the indicated event vectors. Fix a threshold $q$.

Take each ordered distinct pair $y,z\in T$ that has a common neighbor
in $A$ and satisfies
$$
|N_B(y)\cup N_B(z)|\le b-q.
$$
For each degree label $(d_A,d_B)$ in $T$, include the columns
$(\psi,f_y,f_z)$ if $y$ has that label and zero otherwise. Include
a second set with $y,z$ exchanged. For each degree label $(d_T,d_B)$
in $A$, sum the following ten columns over common neighbors $x$ of
that label with $d_B(x)\ge q$,
$$
\psi, f_x, S_T(x), S_B(x), P_T f_x,P_B f_x,
f_y,f_z,P_y f_x,P_z f_x .
$$
Every such $x$ forces the pair to pass the union test by triangle
freedom. A pair that passes may have no such $x$. Keep the endpoint
columns even then. Sum ten times the real Gram matrix over the pairs
and average over physical orders of the given sizes. The result is
positive semidefinite. Labels can be combined by summing columns.

## Evaluation from two marked events

* For endpoint products use $(y,z)$ with factor $t(t-1)$.
* For a product with just one witness mark the edge $x,y$ with
  factor $at$. For $k=d_T(x)$ there are $k-1$ choices of $z$.
  If $k<2$ omit the term. The sums of $f_z$ and $P_z f_x$ are
  $S_T(x)-f_y$ and $P_T f_x-P_y f_x$. Both products of $f_z$ with
  $f_x$ and $P_T f_x$ coincide with its product with $P_z f_x$.
  In particular their sums are $p_x-\operatorname{Re}(f_y^* f_x)$.
  The endpoint vectors are orthogonal to $S_B(x)$ and $P_B f_x$
  by triangle freedom. Pairings of $P_T f_x$ against the state
  or a member of $T$ allow the projection to be removed. These
  identities use no individually resolved projection on the marked
  context. The other endpoint label uses the exchange $y,z$.
* For two witnesses $x,x'$ use factor $a(a-1)$ when distinct and
  factor $a$ with a dummy second mark when equal. Put
  $I=N_T(x)\cap N_T(x')$, $m=|I|$. There are $m(m-1)$ ordered
  endpoint pairs. A product independent of $y,z$ has that multiplier.
  For dependence only on $y$, replace $f_y$ by its sum on $I$ and
  $P_y$ by $P_I$ and multiply by $m-1$. This works even when both
  columns depend on $y$, by orthogonality within $T$. Use the same
  rule for $z$. If one column depends on $y$ and the other on $z$,
  their product vanishes. Omit $m<2$.

The implementation retains two matrices, on the sums and differences
of the columns exchanged by $y,z$. It retains each fixed column in
the first matrix. Mixed products between the two spaces cancel on
summing both orders, so the two tests together are equivalent to the
unsplit test.

## Verification

Run `python3 -B -S control_same.py`. This evaluates the physical
columns at each ordered pair and forms the sums and differences
before taking inner products. It compares 238,950 entries on the
original and split matrices, for thresholds zero, four and six and
two label groupings. All 198 matrices on H33 and its two refinements
pass exact PSD checks. The other 54 matrices use formal complex
data of sizes $(10,10,11)$ and check the identities only. In
particular, the physical refinement of sizes $(10,20,21)$ tests
814 qualifying witness occurrences at threshold six.
