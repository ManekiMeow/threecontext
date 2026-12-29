# Counting an edge total from either end with a marked root

Fix \(i\in A\) in one ordered degree class \(d\). Write
\(t=10p_i\). Use the seven marks
\[
 1,\ t,\ t^2,\ m,\ n,\ u,\ v,
\]
where \(m,n\) sum \(10p\) on its neighbor lists in \(B,C\), and
\(u,v\) are ten times the squared norms of \(P_B f_i,P_C f_i\).
Use a triangle-free extension containing the actual support.

## Exact identities for arbitrary sizes

For each mark \(z_i\) and edge count \(E_{XY}\) use
\[
 z_i E_{XY}=\sum_{j\in X} d_Y(j)z_i=\sum_{j\in Y} d_X(j)z_i .
\]
The two-mark table gives each sum after averaging over \(i\) in the
usual convention, with the class indicator inside the average.
Multiply by the number of partners and add the root term when the
partner context is \(A\). For \(t^2\) use the
[conditional second moments](joint_covariance.py). The two list
masses are available even if a list includes the partner. For
\(u\) use only sums whose partner lies outside \(B\), and likewise
avoid \(C\) for \(v\). At least one choice is available for every
combination. Equate the two expressions whenever both are available.

## Probability and projection inequalities

At \((10,10,11)\) with the [inventory lift](JOINT_INVENTORY.md),
any lower or upper bound on a linear combination of the edge totals
valid across the allowed populations gives a nonnegative slack \(L\).
Average each mark with weight \(L\) by the identities above. The
following blocks are positive semidefinite pointwise and hence also
after this weighting,
\[
 \begin{pmatrix}1&t\\t&t^2\end{pmatrix},\quad
 \begin{pmatrix}m&t\\t&u\end{pmatrix},\quad
 \begin{pmatrix}n&t\\t&v\end{pmatrix},\quad
 \begin{pmatrix}10-m-n&t\\t&t-u-v\end{pmatrix}.
\]
The first is an outer product. For the other three project the
vectors \(\sqrt{10}\psi,\sqrt{10} f_i\) onto the two neighbor lists
and their joint orthogonal complement. The lists are mutually
orthogonal by triangle freedom. Each list gives inner product
\(t\) by the state equation, so the remaining product is \(-t\).
Reverse the sign of one remaining vector. This proof works for
real and complex rays.

Use \(9t^2\le10t\) and bound each of the last three top-left
entries by \(10k/9\), for \(k=d_B(i),d_C(i),b+c-9-d_B(i)-d_C(i)\)
respectively. The first two bounds sum the cap over neighbors,
and the last sums it over nonneighbors in the two contexts and
subtracts ten. The determinant inequalities therefore give
\(9t^2\le10k\) times the corresponding bottom-right entry.

## Usage and checks

Use [joint_edge_totals.apply(s)](joint_edge_totals.py) after
`joint_covariance.apply` to impose the identities only. With the
inventory lift in place, mode `"range"` adds tests on \(2U+V\)
and \(U\), where \(U\) counts contacts between the tens and \(V\)
counts contacts incident with the eleven. Mode `"full"` adds
\(V\) and each mixed pair separately. If a statistic is constant
across the populations, require equality for all seven products.
The extra conditions use no new coordinates.

Run `python3 -B -S control_edge_totals.py`. The control computes
all three edge counts and all seven marks on physical H33 triples
and their unequal refinements. It compares all entries exactly,
exercises both orderings of the edge totals with the actual
witness ranges, and checks the weighted matrices with integers.
