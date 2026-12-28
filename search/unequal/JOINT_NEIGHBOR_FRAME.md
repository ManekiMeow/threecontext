# Correcting neighborhood sums for their state components

[This extension](joint_neighbor_frame.py) applies the
[spectral bound](SPECTRUM.md) simultaneously to all neighborhood
columns without introducing any scalar variables. It also recovers
incidence equations after multiplication by a population count. It
works in any dimension, with real or complex events.

Use `joint_neighbor_frame.apply(s)` after building the full joint
model. The grouping options are `mode="full"` or `mode="side"`,
optionally followed by `threshold=4` to keep just the two threshold
bits. For degrees three and four at $(10,10,11)$ the default adds
36 equations, three weighted matrices of order 19 and a frame matrix
of order 27. The option `lift=True` enlarges the last block to 47.
With threshold four these orders are also upper bounds on larger
degree ranges. The balance equations always use full degrees.

## Products against class counts

In a physical context $X$ of size $a_X$, for a class $U$ write
$D_U(j)$ for the number of neighbors of $j\in X$ in $U$. For a class
of $X$ itself use the indicator of membership in $U$. Put
$$
q_i=\sum_{j\in X}D_U(j),\qquad
Y_i=10\sum_{j\in X}D_U(j)f_j,\qquad
m_i=(\psi,Y_i)=\sum_{j\in X}t_j D_U(j),\qquad i=(U,X),
$$
where $t_j=10p_j$. Before taking any expectations, a full degree class
gives $q_i=d_X(U)n_U$, with $n_U=|U|$ and the degree $d_X(U)$ taken
as one for a class of $X$. For coarser classes add the contributions
from full classes.

The [population](joint_population.py) and
[neighborhood](joint_neighbors.py) data already give products of
counts, $q$'s and vector inner products. Crucially, $m_i n_V$ is also
available in expectation. Sum the marked root's neighborhood mass
against the state over all pairs of roots in $U,V$. For $U$ in $X$
use the root's own mass instead. This uses all cells adjacent to
the first root, including the other mark if applicable. Weight
distinct pairs by the product of the sizes, or $a(a-1)$ in a single
context of size $a$. On a repeated root use the corresponding single
mass moment with multiplier $a$. This gives $m_i q_k$ as well.
All products in this note are formed **before** averaging over
size-preserving permutations.

For any $B\ne X$, sum incidence from both endpoints to obtain
$$
\sum_{U\subset B} m_{(U,X)}n_V
 = \sum_{U\subset X}d_B(U)m_{(U,X)}n_V
$$
for every full class $V$. Use one representative of each ordered
pair of target and source sizes.

For each distinct target size use the scalar Gram of $D_U(j)$
together with all class counts $n_V$ held constant as $j$ varies.
Sum it over $j\in X$ with weights $\alpha+\beta t_j$.
Use $(\alpha,\beta)=(10,-9)$, and in a ten with two tens present
also $(-2413,12000)$ by the [floor](TT_HIGH_FLOOR.md). The mixed
term is $\alpha q_i n_V+\beta m_i n_V$, and the count block is
$(a_X\alpha+10\beta)n_V n_W$. As usual we may omit columns, here
the last count of each source and the last neighbor class of every
source outside $X$.

## The frame block

The unknown products $m_i m_k$ would be needed to center the vectors
exactly. Instead, choose $r_X$ to be an integer near $90/a_X$ and put
$$
W_i=9Y_i-r_X q_i\psi,\qquad
b_i=(\psi,W_i)=9m_i-r_X q_i,\qquad i=(U,X).
$$
All entries of the Gram $G$ of $W_i$ are available. For columns
assigned to the same $X$ write
$$
\delta_j=10-9t_j,\quad \sigma_X=\sum_{j\in X}\delta_j=10(a_X-9),
\quad e_i=\sum_{j\in X}\delta_j D_U(j)=10q_i-9m_i .
$$
By nonnegativity of the deficits, the following gives a block
upper bound on the state products in this target, for $k=(V,X)$.
$$
\begin{aligned}
B_{ik}
 &= \sigma_X\sum_{j\in X}\delta_j D_U(j)D_V(j)
    -(10-r_X)\big((10+r_X)q_iq_k-9m_i q_k-9m_k q_i\big),\\
B_{ik}-b_i b_k
 &= \sigma_X\sum_{j\in X}\delta_j D_U(j)D_V(j)- e_i e_k.
\end{aligned}
$$
The second line is a PSD matrix, the Gram of pairwise differences
$D_U(j)-D_U(l)$ with weights $\delta_j\delta_l$ for $j<l$. This
also covers $\sigma_X=0$. Set $B_{ik}=0$ across disjoint targets.

Let $D_{ik}$ be the indicator of equal targets and $J$ the all-ones
matrix. Write $\circ$ for entrywise product. Let $H$ bound $20F$
off the state, with $F$ the sum of the three context projections.
Then $H\le60$ and
$$
(HD-20J)\circ G + (60-H)B
\succeq 20(3D-J)\circ bb^T \succeq 0 .
$$
Indeed, the difference on the left is the sum of
$(HD-20J)\circ(G-bb^T)$ and $(60-H)(B-D\circ bb^T)$.
The first is positive semidefinite by the frame bound on the vectors
$W_i-b_i\psi$, each in its target and orthogonal to the state.
The second is positive semidefinite by the difference identity.

Use one column per target and class after omitting the last class
of each source. The stronger option retains the right-hand Gram
implicitly. Take three auxiliary vectors $u_X$ with Gram
$20(3I-J_3)$. The right side is the Gram of $b_i u_X$. Append
columns $10n_V u_Z$ and $10u_Z$ for the first two targets $Z$,
again dropping the last class per source. Only the mixed and new
products of these columns are needed. Replacing the leading block
by the left side preserves positivity.

## Checks

Run `python3 -B -S control_neighbor_frame.py`. It uses direct
labelled vectors on H33 and both splits. The frame block is compared
entrywise with the sum of the centered frame form, the weighted
pairwise-difference form and the auxiliary Gram. The check tests
the coefficients for $H=41$ as well as the actual generic bound
$H=60$ on these larger examples. Only the latter is imposed there.
