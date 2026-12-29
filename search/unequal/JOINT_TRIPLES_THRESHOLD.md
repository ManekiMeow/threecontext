# Private-list thresholds and coverage

[These tests](joint_triples_threshold.py) complement the
[singleton subtraction](JOINT_TRIPLES_PRIVATE.md). The hypotheses
are the same, including **maximal triangle freedom**. They need no
new variables and work for any sizes, in any dimension, over either field.

## Two ways to sum the same Gram

Fix the ordered degrees $d=(d_B(x),d_C(x))$ of $x\in A$. For a
second event $y\in A$ with $y\ne x$ write
$$
R=N_B(x)\setminus N_B(y),\qquad U=N_C(y)\setminus N_C(x),
\qquad r=|R|,\quad u=|U|.
$$
For each $v\in U$ let $T_v=N_B(x)\cap N_B(v)$ and $t_v=|T_v|$.
Use $G(x,y,v)$ for ten times the real Gram of
$$
\psi,\quad f_x,\quad S_B(x),\quad S_C(x),\quad P_Bf_x,\quad f_y,\quad f_v .
$$
Here $S_X(x)$ sums the event vectors on the $X$ list of $x$ and $P_B$
projects onto the span of $B$. Count triples of this form in two ways.

* Mark $x,v$ with $v\in C$ missing $x$. Then $t_v$ is known and
  the choices of $y$ are precisely $N_A(v)$.
* Mark $x,y$. Then $r,u$ are known and the choices of $v$ are precisely $U$.

As in the singleton subtraction, replace the varying column by its cell
sum, using orthogonality for its diagonal. Multiply entries omitting
that column by the number of choices. Average over orders of physical
contexts with the prescribed sizes. Use $ac$ times the first pair
average and $a(a-1)$ times the second, inserting the same degree
indicator on both sides. Their difference is zero. In zero-based
indices we retain the six entries $(0,2),(0,3),(4,4),(2,5),(3,5),(4,5)$.
These include the matches of both list masses, the squared projection,
and three inner products with the event $f_y$.

## Thresholds

For an integer $k$ restrict the first sum to $t_v\le k$ and subtract
the second sum restricted to $r\le k$. Since $T_v\subseteq R$ by
triangle freedom, the difference sums $G$ on precisely the triples
with $t_v\le k<r$. This is a positive semidefinite matrix. Equivalently
one can take the second sum restricted to $r>k$ minus the first
restricted to $t_v>k$. The case $u=1$ always has $t_v=r$, so it
cancels from either expression, even at $r>k$.

The implementation uses $2\le k<d_B(x)$. The case $k=1$ is already
a principal submatrix of the singleton subtraction at $|T_v|=1$.
Indeed $t_v\ge 1$ by maximality, and $u=1,t_v=1$ forces $r=1$.
Larger thresholds $k\ge d_B(x)$ give the total identity again.

## Number of contacts

Count the edges between $R$ and $U$. Each $v\in U$ has
$t_v\ge1$ neighbors there by maximality on the missing edge $xv$.
Each $i\in R$ also sees at least one member of $U$, by maximality
on $iy$. Thus
$$
\sum_{v\in U}t_v\ge \max(r,u).
$$
This includes $u=0$, since then $r=0$ too. Let $G_6(x,y)$ be the
first six columns' Gram, at the same scale. In the first sum use
$t_v G_6(x,y)$ per triple. In the second use $\max(r,u)G_6(x,y)$
**once per ordered pair**. The difference is positive semidefinite
because its weight for each $x,y$ is the nonnegative slack above.
This argument needs columns independent of $v$.

## Deficits and controls

For both differences, sum the same nonnegative weights times
$10-90p$ on each part of the following partitions. Use $\{x\}$,
$\{y\}$ and the rest of $A$, then $N_B(x)$ and its complement in
$B$. In $C$ use $N_C(x)$ and its complement. For thresholds only,
split $\{v\}$ out of the complement. All masses follow from Gram
diagonals, orthogonality inside a context, and total probability one.

Call `joint_triples_threshold.apply(s)` after the base model.
Use `edges=False` to skip the contact lower bound. Run
`python3 -B -S control_triples_threshold.py` for direct integer
checks on H33 and its two labelled splits. The [control](control_triples_threshold.py)
builds $R,U$ and counts the actual incidences between them.
