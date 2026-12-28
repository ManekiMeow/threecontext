# A 39-edge pair needs at least two exceptional pairs

In the [39-edge setting](TT39_BOUND.md), one degree-three event per
ten and all others degree four, we have **$D\ge2$**. Here $D$ counts
the unordered pairs of codegree zero or three on either side. As in
the spectral bound, probabilities, third size and dimension are
arbitrary, over either field. Thus the number of four-cycles is
between 14 and 19.

## A dual on all possible individual columns

A useful observation for a pair of tens applies without degree
assumptions. Suppose that a family of distinct subsets of the row
ten contains every column of the incidence matrix. No two columns
can coincide by the nine-event argument. Use the
[zero-rectangle dual](../../exclusions/27-thirty-one-edges.md)
on the entire family, allowing more than ten columns.

Indeed pad the state-weighted vectors on the column side by zero
vectors for all unused subsets. They remain orthogonal and sum to the
state. Their products with the row vectors vanish on noncontacts,
and the coefficients projected on any third-context ray are still
supported on a zero rectangle. Therefore a symmetric matrix with
zero diagonal, entries $-20$ at all incidences and the two families
of positivity tests contradicts existence. This argument deals
simultaneously with all choices of ten columns in the family.

## Codegree counts on one side

Suppose $D=1$. Orient as in the spectral bound and label the low
row 0. Use the same notation $r_i=h_{i0}-1$, $t=\chi_0$ where
$\chi$ is the low column. Let $L=HH^T$, so $L_{ii}=4-\mathbf1_{i=0}$
and $L_{ij}=h_{ij}$ for $i\ne j$. Each row sum of $L$ is
$4L_{ii}-\chi_i$.

* If the exceptional pair contains 0, it has codegree zero since
  $\sum_{i>0} r_i=-t$. Label its other endpoint 1. For $t=0$ one
  further row, labeled 2, has $r_2=1$. All other $r_i$ are zero.
  Write $e=0$.
* Otherwise all $r_i$ vanish, $t=0$, and rows 1 and 2 form the
  exceptional pair. Write $e=h_{12}-1$ in $\{-1,2\}$.

Assign $\chi$ on the labeled rows, allowing exchange of 1 and 2
in the second case. Disjoint rows cannot both see the low column.
Group the remaining high rows by $\chi$ so the column has sum three.
Except for a possible exceptional high pair, draw an edge between
high rows when their codegree is two. The ordinary degrees needed
are
$$
3-r_i-\chi_i-e\mathbf1_{i\in\{1,2\}}.
$$
When $e\ne0$ take the counts of rows joined to both, just 1, just 2,
and neither in each $\chi$ group, meeting both endpoint degrees.
Fill the remaining degrees by the [initial segment rule](ONE_DEFECT.md),
exchanging only rows with identical $r_i$, $\chi_i$ and earlier
contacts.

## Two determinants and reflection

We must have
$$
\det L=(\det H)^2,\qquad \det(L-\chi\chi^T)=0
$$
since removing the low column leaves nine columns. Apply the
[four integer Newton steps](FINAL_DEFECTS.md) to
$2M_{ij}=2L_{ij}-3+\mathbf1_{i=0}+\mathbf1_{j=0}$, first requiring
$\det(4M+I)>0$. The nine largest diagonal bounds must sum to at
least $27/2$.

| $t$ | $e$ | Codegree patterns | Square | Both determinants | After reflection |
|---:|---:|---:|---:|---:|---:|
|1|0|421|15|12|9|
|0|0|2951|113|94|57|
|0|$-1$|1089|55|45|19|
|0|2|347|21|13|13|

In every remaining case $\det L>0$. Hence $H^TL^{-1}H=I$. Take
the family consisting of $\chi$ and every individual four-subset
$U$ whose indicator $v$ satisfies
$$
v^TL^{-1}v=1,\qquad v^TL^{-1}\chi=0.
$$
Use all of them together without checking orthogonality among
the four-subsets. In each of the 98 cases one integer dual on
this family gives the contradiction.

Run `python3 -B -S tt39_one.py` with ordinary assertions to check
[the arithmetic](tt39_one.py) and [the data](tt39_one.json.gz).
The [variable-size dual checker](column_dual.py) uses integer
elimination on the separate-zero-sum space and each maximal
zero rectangle's equal-sum space. Optional regeneration uses
`--generate`.
