# Counting two paths with one squared amplitude

[joint_scatter.py](joint_scatter.py) adds linear conditions for
arbitrary sizes in the [joint model](JOINT.md), assuming positive
events, triangle freedom and $p_i\le1/9$. The argument works in any
dimension over either field. The graph need not be maximal.

## Which sum is missing from the old path tests?

Fix $x\in A$ and $y\in J$, where $J=A$ or $C$. Require $x\ne y$
and $x\not\sim y$. For the intermediate context $B$ take either list
$$
L=N_B(y)\cap N_B(x)\quad\text{or}\quad L=N_B(y)\setminus N_B(x)
$$
and call these the common and private lists. Write $l=|L|$,
$t_i=10p_i$, $f_i=\sqrt{p_i}g_i$ and $z_{uy}=|g_y^*g_u|^2$.
Put
$$
v_u=\sqrt{10}g_y^* f_u,\quad E=\sum_{u\in L}|v_u|^2
   =\sum_{u\in L}t_u z_{uy},\qquad N=\left|\sum_{u\in L}v_u\right|^2.
$$
The [swapped moments](JOINT_SWAPPED.md) already give $N$ on the
common list and supply the private value by subtracting the common
sum from $\sqrt{t_y}$. Group the pairs as there, using the degree of
$y$ towards $B$, the common count there, and the two degrees of $x$
clipped to $[3,4]$. For $J=A$ also group by the degree of $y$ and
common count in $C$. All formulas below can be summed in those groups
whenever the coefficients are constant.

For one pair the following nonnegative slack measures the spread
of the amplitudes.
$$
lE-N=\sum_{u<u'\text{ in }L}|v_u-v_{u'}|^2.
$$
At $l=1$ the slack vanishes exactly. At $l=0$ both $E$ and $N$
are zero and we drop the list. Keeping only an overall Cauchy bound
can lose how the slack depends on $l$. We can compute both $\sum E$
and $\sum(l-1)E$ independently, and for $J=A$ there is an additional
count using paths through $C$.

## Exact sums

All sums here range over eligible ordered pairs $(x,y)$, averaged over
physical orders with the specified sizes $(a,b,c)$. A pair average
is multiplied by $a(a-1)$ for $J=A$ or $ac$ for $J=C$, including
when some profiles carry weight zero. Each reordering is a bijection
of the corresponding physical orders.

1. For $\sum E$ mark an edge $u\in B$, $y\in J$ first. Its weight is
   $t_u z_{uy}$. On the common list $x$ has
   $d_A(u)-[J=A]$ choices. On the private list there are
   $a-d_A(u)-[J=C]d_A(y)$ choices. The two sets excluded in the
   cross case are disjoint by triangle freedom. This count works
   within each retained degree class of $y$.
2. For $\sum(l-1)E$ mark **distinct ordered** $u,u'\in B$, then a
   common neighbor $y\in J$. The sum of $t_u z_{uy}$ over these $y$
   is $10\|P_{N_J(u)\cap N_J(u')}f_u\|^2$ in the pair Gram.
   On the common list multiply by
   $|N_A(u)\cap N_A(u')|-[J=A]$. On the private list multiply by
   $a-|N_A(u)\cup N_A(u')|$. In the private case with $J=C$, this
   still counts $x\sim y$. Subtract the sum over edges $u,y$ of
   $(d_B(y)-1)d_A(y)t_u z_{uy}$. Every omitted neighbor of $y$
   misses both $u$ and $u'$.
3. For $J=A$ put $h=|N_C(x)\cap N_C(y)|$. To get $\sum hE$, mark
   $u\in B$ and $w\in C$. Sum $t_u z_{uy}$ over common $A$ neighbors
   $y$ as in step 2. Multiply this time by
   $|N_A(u)\cap N_A(w)|-1$ on the common list or
   $|N_A(w)\setminus N_A(u)|$ on the private list. This couples the
   two intermediate contexts even if the degree distributions are
   quite different.

The three marked-pair multipliers above are $b|J|$, $b(b-1)$ and
$bc$ respectively. Terms with no common $y$ are skipped.

## Bounds without new variables

Take $Z=\sum_{u\in L} z_{uy}$. The pair Gram for $x,y$ gives
$w=t_y Z$ by projecting $f_y$ onto the list. Consequently
$$
N/l\le E\le w+(10-9t_y)/9,
$$
since $9E\le10Z$ and $Z\le1$. For a singleton use $E=N$ instead
at both ends.

For $J=C$ the signed sum $\sum(l-r)E$ is known by steps 1 and 2.
For $J=A$ use $\sum(\alpha l+\beta h-r)E$ with
$(\alpha,\beta)=(1,0),(0,1),(1,1),(1,-1)$ by all three counts.
Bound the sum above and below by inserting the appropriate endpoint
according to the sign of each coefficient. The module takes $r$ at
the observed breakpoints for nonsingletons. No distribution or
independence approximation enters these bounds.

Call `joint_scatter.apply(s, compact=True)` after the swapped moments.
This adds 236 scalar inequalities on the degree-three/four catalogue
for $(10,10,11)$, without extra variables. Omitting `compact=True`
also imposes compatibility of the two bounds in every cell.

## Optional exact matching

With `flow=True` allocate $E$ separately for each nonsingleton cell
and impose all the counts above as equalities. There is also an exact
sum for each clipped degree class of $x$ when $J=C$. Mark $x,u$,
requiring adjacency just for the common list. Project $f_u$ onto the
$C$ neighbors of $u$ missing $x$, multiplying the squared norm by
$10ab$ in this pair average. For $J=A$ use the same sum if
[residual traces](JOINT_RESIDUAL.md) have already been included.
Multiply the trace by $a$ and in the common case remove the terms
$y=x$ via the reverse edge energies.

Write $M=\sum_{u\in L}t_u$. Since $0\le z_{uy}\le1$,
$$
0\le10Z-9E\le10l-9M,\qquad 0\le10Z-9w=(10-9t_y)Z.
$$
The total of the last expression over the common and private lists
is at most $10-9t_y$. When $J=A$, include the two corresponding
lists through $C$ in that same budget. All these events are mutually
orthogonal because they are neighbors of $y$. Even if the two
physical orders have identical sizes and cell labels, include their
two contributions with multiplicity.

With `flow=True, z=True` retain $Z$ as well, matching its sums by
degree of $y$ via step 1 with $z_{uy}$ in place of $t_u z_{uy}$.
This variant needs the edge squares in [joint_density.py](joint_density.py).
Without `z=True` use $9E\ge9w-10l+9M$ and bound the sum of
$9(E-w)$ on every subset of these lists by the common budget.
New coordinates are ordinary pair averages including the cell
indicator. They lie between 0 and $10/9$ by $E\le10Z/9$ and $Z\le1$.

Run `python3 -B -S control_scatter.py` with assertions enabled.
[The exact check](control_scatter.py) compares all seven marks of
every cell to direct labelled sums on H33, an asymmetric split and
an all-unequal split. It also checks the signed bounds and both
matching variants with integer arithmetic.
