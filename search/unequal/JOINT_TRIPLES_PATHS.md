# A Gram matrix of four two-edge path sums

[This test](joint_triples_paths.py) extends the
[marked path identities](JOINT_TRIPLES_STARS.md).
It needs a triangle-free extension but no restriction on the degrees,
probabilities, field, dimension or context sizes. It uses no new variables.
For $(10,10,11)$ it adds two matrices of order at most 26.

## Columns

In physical order $(A,B,C)$ of sizes $(a,b,c)$ write $S_X(i)$ for the
sum of $f_y$ over the $X$-neighbors of $i$, and $P_X$ for projection onto
the context $X$. Write $m_X(i,j)$ for the number of common $X$-neighbors,
including $m_X(i,i)=d_X(i)$. For $i\in A$ start with
$$
 \psi,\quad f_i,\quad P_Bf_i,\quad P_Cf_i,\quad
 Q_B(i)=P_CS_B(i),\quad Q_C(i)=P_BS_C(i).
$$
For each choice $(X,Y)=(B,C)$ or $(C,B)$ include
$$
 L_{X,A}(i)=\sum_{y\in N_X(i)} S_A(y),\qquad
 L_{X,Y}(i)=\sum_{y\in N_X(i)} S_Y(y).
$$
The path to $A$ includes returns to $i$. Group the $y\in X$ into
classes $D$ by the two bits $[d_A(y)\ge4],[d_Y(y)\ge4]$.
For each class include the two columns
$$
 \sum_{y\in N_X(i)\cap D} \psi,\qquad
 \sum_{y\in N_X(i)\cap D} f_y .
$$
Use ten times the real Gram summed over $i$ and averaged over compatible
physical orders. This is positive semidefinite by construction,
including for complex vectors.

## Products of the first six columns

Sum over $i$ as $a$ times the root average. The products involving
only the first four columns are ordinary pair data. In particular
$P_B f_i$ and $P_C f_i$ have orthogonal supports by triangle freedom.
For $Q_X$ we have
$$
 \langle\psi,Q_X\rangle=\sum_{y\in N_X(i)} p_y,\qquad
 \langle f_i,Q_X\rangle=\langle P_Y f_i,Q_X\rangle=0,\qquad
 \|Q_X\|^2=\sum_{y\in N_X(i)}\langle S_X(i),P_Y f_y\rangle.
$$
The first and last sums use the marked edge $i,y$, with multiplier
$a|X|$. The remaining products, in the order
$\langle P_Bf_i,Q_B\rangle$, $\langle P_Cf_i,Q_C\rangle$,
$\langle Q_B,Q_C\rangle$, are the
[second projection moments](../degree30/twice.py) with indices
$(1,3),(2,4),(5,6)$, summed over all root degrees.
Throughout, take real parts only after the indicated projections.

## Mixed products

For the class columns use the edge $i,y$ again. State products and
products with $f_i$ are direct. Against $f_y$ the projections $P_X f_i$
and $P_Y f_i$ give $\langle f_i,f_y\rangle$ and zero respectively.
The two $Q$ columns give
$\langle Q_X,f_y\rangle=\langle S_X(i),P_Y f_y\rangle$ and
$\langle Q_Y,f_y\rangle=0$.

For the path columns take the **last** event $z$ first, using
$$
 L_{X,J}(i)=\sum_{z\in J}m_X(i,z)f_z,\qquad J\in\{A,Y\}.
$$
When $z=i$ use $a$ times the root average with weight $d_X(i)$.
For $z\in A\setminus\{i\}$ use $a(a-1)$ times the pair average.
All products are present, including
$\langle Q_X,f_z\rangle=\langle S_X(i),P_Y f_z\rangle$
and its exchange. For $z\in Y$ use $a|Y|$ and the $(A,Y,X)$ order.
If $m_X(i,z)>0$ then $i,z$ are nonadjacent. Against $f_z$, the two
$Y$-projections $P_Y f_i,Q_X$ therefore give zero and
$\langle S_X(i),f_z\rangle$, respectively. The other projections
use $P_X f_i,P_X f_z$ from that pair.

## Products among the path and class columns

Write every such column as a sum over $y\in N_X(i)$, with summands
$S_A(y), S_Y(y)$ or the class-selected $\psi,f_y$. For any two of
these columns with summands $V(y), W(z)$, the sum of products is
$$
 \sum_{y\in X,\ z\in X'} m_A(y,z)\langle V(y),W(z)\rangle.
$$
The right side counts each possible common root $i$ once.
For $X=X'$ use $|X|$ times a single-mark average with coefficient
$d_A(y)$ on the diagonal, and $|X|(|X|-1)$ times the ordered pair
average off it. For $X\ne X'$ use $|X||X'|$. In this case $y,z$
are nonadjacent whenever $m_A(y,z)>0$, so neither summand's
neighbor lists contain the other mark. Relabeling the contexts in
these evaluations permutes compatible physical orders bijectively.

Call `joint_triples_paths.apply(s)` after `unequal.build(..., twice=True)`.
Run `python3 -B -S control_triples_paths.py` with assertions enabled to
check all ordered views against directly constructed vectors on H33
and its asymmetric and all-unequal splits. This compares 588, 836
and 2,600 entries respectively using integer arithmetic.
