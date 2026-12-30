# Coupling both neighbor lists through their common center

[Generator](joint_hub.py) · [Direct check](control_hub.py) · [Trial diagnostics](joint_trial.py)

These matrix conditions apply to any positive three-context GHZ
realization and any triangle-free extension. No restriction on degrees,
probabilities, field, dimension or maximality is needed. They use the
same two-event data as the [endpoint tests](JOINT_ENDPOINT.md).
In that calculation a missing pair indexes a sum over all its
witnesses. Here **a single center indexes two sums**, one over each
neighbor list. Both lists retain the projections onto the center itself.

## Columns

Use physical order $(A,B,C)$ of sizes $(a,b,c)$, state-weighted vectors
$f_x$ summing to the unit state $\psi$, and real parts of inner products.
Let $P_x$ denote the orthogonal projection onto the span of $f_x$
(even for a higher-rank measurement), and $S_D(y)$
the sum of the $f_i$ over neighbors of $y$ in $D$.

For each $x\in A$ form the following columns.

1. For each degree $d=(d_B,d_C)$ use four columns
   $(\psi,f_x,S_B(x),S_C(x))$ when $d(x)=d$, and zero otherwise.
2. On each side $D=B,C$ separately let $E$ be the other side. Label
   each $y\in D$ by $h=(d_A(y),d_E(y))$. For each label, sum
   $$
   \psi,\ f_y,\ S_A(y),\ S_E(y),\ f_x,\ P_x f_y
   $$
   over all $y$ of that label adjacent to $x$.
3. Optionally add the first five columns of step 2 summed over **all**
   $y$ of each label, including nonneighbors.

One may combine labels by summing their columns. The implementation
retains exact center labels. Use ten times the sum over centers of the
real Gram matrices. This is positive semidefinite, as is its average
over all physical orders of the same sizes. The last column of step 2
retains individual projections even when $x$ has many neighbors.

In step 2 sum over labels on side $D$. Columns one, two, five and six
then equal $d_D(x)\psi,S_D(x),d_D(x)f_x,f_x$ respectively. For the
last equality project the whole state onto $x$ and use zero overlaps
off the list. Each of these four vectors is available by summing
step 1 with the indicated degree weights. The generator pairs these
four identities with every column separately on both sides.

## Evaluation with at most two marked events

* For two center columns use the table on two distinct events of $A$,
  averaging out the second. Multiply by $a$.
* For a center column against a sum over side $D$ use the pair $(x,y)$
  with factor $a|D|$. Each of the four center vectors projects to $f_x$
  on the ray $x$. Therefore its product against $P_x f_y$ is the product
  of $f_x$ with $f_y$. The other terms use ordinary list sums.
* For two sums mark the partners $y,z$ in their respective contexts.
  The common center ranges over $I\subseteq A$, starting with all of $A$
  and imposing $x\in N_A(y)$ or $x\in N_A(z)$ for each sum of step 2.
  These intersections are unions of cells of the two marks.
  Two columns independent of $x$ give their ordinary product times
  $|I|$. If a column depends on $x$, replace $f_x$ by the sum over $I$
  and $P_x f_y$ by $P_I f_y$, with $P_I$ projection onto the span of $I$.
  There is no factor $|I|$ in this case. When both columns depend on
  $x$, the replacement still works since different centers lie on
  orthogonal rays. If $I=A$ and the varying column is $f_x$, the sum
  is $\psi$. When a projection is required the corresponding incidence
  has already been imposed.
* The partner factors are $bc$ across the two sides, $|D|(|D|-1)$
  for distinct partners on side $D$, and $|D|$ for a repeated partner.
  In the last case use a dummy distinct partner but take both lists
  from the first mark. In a cross pair each ordinary neighbor sum
  includes the other mark if adjacent, even when one sum is unrestricted.

Thus no additional moment coordinates are required.

## Smaller test for the degree-two solve

The `--hub` test uses both flags $d_A(y)\ge4,d_E(y)\ge4$ in
step 2 and only $d_A(y)\ge4$ in step 3. In the all-false class
of each step omit the $\psi,f_y,f_x$ and (when present) $P_x f_y$
columns. These are recovered by subtraction from the corresponding
totals. In step 3 those totals are $|D|\psi,\psi,|D|f_x$.
Keep the step 2 identities against every column before compression.
The smaller test is a fixed congruence, so its necessity does not
depend on the reconstruction argument.

## Verification

Run `python3 -B -S control_hub.py`. The control sums the columns
directly at the individual centers, then compares them to the expressions
in the pair tables. It tests full labels and labels grouped by the two
indicators for degree at least four, both with and without step 3.
It also checks the smaller test directly. Across 302 center
occurrences this covers 353,824 matrix entries and
30,976 scalar identities. All 60 matrices on H33, an asymmetric
variant and a further refinement pass exact positivity checks. The
remaining fifteen matrices use a formal complex example of the target
sizes with an indefinite Hermitian form. These verify identities only.
The shared Hermitian arithmetic is also exercised by
`python3 -B -S control_endpoint.py`.
