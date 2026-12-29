# Centering the scalar neighborhood data

Use `joint_neighbor_center.apply(s, mode)` with the joint model. Either
full or side grouping works. The [extension](joint_neighbor_center.py)
requires only existing pair moments and adds one PSD per distinct
context size.

Take physical context $X$ of size $a$. A class $U$ is specified by its
source $Y$ and the two degrees, possibly coarsened. For each $j\in X$,
let $h_j$ have two coordinates per class. These are the number of
neighbors of $j$ in $U$ and the sum of their $t_i=10p_i$. If $Y=X$,
use the singleton $j$ when it belongs to $U$, and the empty set
otherwise. The [neighborhood Gram](joint_neighbors.py) provides
$H = \sum_j h_jh_j^T$ averaged over size-preserving permutations.

There is also a formula for the outer product of the column totals.
For a full degree class $V\subseteq U$, put $d_X(V)=1$ when $Y=X$,
and use the degree towards $X$ otherwise. Then

$$
\left(\sum_{j\in X} h_j\right)_{U,\bullet}
 = \sum_{V\subseteq U} d_X(V)
 \left(|V|,\sum_{i\in V}t_i\right).
$$

Take products on the right using the
[full population moments](joint_population.py), even when coarsening
the classes on the left. The difference

$$
aH - \left(\sum_j h_j\right)\left(\sum_j h_j\right)^T
= \sum_{j<k}(h_j-h_k)(h_j-h_k)^T
$$

is positive semidefinite. Average this identity over permutations.
No products of separately averaged quantities occur.

In the block we can omit one count coordinate of $X$ because the
self counts sum to one. In full mode the count total for each other
source is also a linear combination of the self counts, so omit one
count coordinate per source. Keep all mass coordinates. For the
3–4 range on two tens and an eleven this gives two blocks of order 21.

`python3 -B -S control_neighbor_center.py` checks the coefficients
against pairwise differences on H33 and both splits in both modes.
