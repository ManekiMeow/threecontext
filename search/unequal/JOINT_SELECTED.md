# Keeping individual event projections in the matching Gram

[Code](joint_selected.py) · [Check](control_selected.py) · [Earlier matching tests](JOINT_HARMONIC.md)

The [signed matchings](JOINT_HARMONIC.md#matching-labels) give
additional tests without new coordinates. Work over either field in any
dimension on a positive three-context GHZ realization, in any
triangle-free extension. No restriction on degrees is needed.

## Eight columns

Let $B$ be the target of size $n$. For a source event $x$ on either
of the other sides, let $X=N_B(x)$ and let $T$ be its list in the
remaining context. Write $F(I)=\sum_{i\in I}f_i$ and $P_I$ for
projection onto the span of these orthogonal event vectors.
For each oriented matching $M$ of $j$ disjoint pairs, with endpoint
set $V$, form the eight columns
$$
\psi, f_x, F(X), F(T), P_B f_x,
F(X\cap V), P_{X\cap V} f_x, F(V).
$$
Use one fixed orientation for each unordered matching. Multiply
by the signed label $v_j(X)_M$. Sum these columns within each
source and degree class, take the real Gram matrix, then sum over
matchings. Use ten times the average over physical orders of the
given sizes. The matrix is positive semidefinite. The first five
columns recover the vector test at this level. The last three
retain the dependence on the individual matched positions.

## Products

Take two sources with target lists $X,Y$, sizes $d,e$ and
$h=|X\cap Y|$. The signed sum for fixed columns is the
[matching kernel](JOINT_HARMONIC.md#matching-labels) $K_j(n,d,e,h)$.
To restrict the sum to matchings through one specified vertex,
choose its partner first. Set
$$
s=K_{j-1}(n-2,d-1,e-1,h-1),\qquad
t=K_{j-1}(n-2,d-1,e-1,h).
$$
Use $s$ only when the common and outside parts are both nonempty,
and $t$ only when both private parts are nonempty. The weights on
the common, left-only, right-only and outside cells, respectively, are
$$
(n-d-e+h)s,\quad -(e-h)t,\quad -(d-h)t,\quad hs .
$$
Each specified vertex must pair with a vertex in the opposite cell
of both cuts. This gives the partner count and the sign. No extra
factor of $j$ occurs because the marked vertex determines its pair.

For a fixed column against a varying one, sum the varying column
on each cell with these weights. The first and second varying
columns use just the cells within their list. For two varying
columns only products at **the same position** survive by
orthogonality. In particular two selected columns on opposite
marks use the weight for the common cell. The full endpoint sum
against a selected column gives the product with the state.

The two-mark table supplies all required products. For example
the product of the five fixed columns with their own list sum
$F(X)$ is $(p(X),p_x,p(X),0,p_x)$ by triangle freedom and the
state sum. For the other list use the ordinary cross-products.
For the common cell use the projection table in
[the terminal calculation](JOINT_TERMINAL_PROJECTION.md).
Outside sums follow by subtraction from the state. Use the same
multipliers for repeated and distinct marks as in the earlier tests.

## Check

Run `python3 -B -S control_selected.py`. The control computes
contributions vertex by vertex using a recurrence on the remaining
matching, then compares the entries with the generator and checks
exact positive semidefiniteness. It uses H33 and its two labelled
refinements, with both degrees and levels one through three.
All 65,664 entries on 21 matrices agree.
