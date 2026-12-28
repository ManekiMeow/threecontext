# Integer neighbor counts by degree class

Assume a [population restriction](JOINT_INVENTORY.md) at degrees three
and four. At an event $i$ of physical context $X$ form the vector
$D(i)$ of twelve counts in the inventory order. In the four slots
of $X$ itself put the indicator of the class of $i$. In each other
context put the counts of neighbors of $i$ in its four classes.

These small counts have an exact domain. Pick a permitted population
in either order, then a nonempty class of $X$. If its degree toward
$Y$ is $d$, the four counts for $Y$ are nonnegative integers of sum
$d$, bounded individually by the sizes of the four classes. Use the
analogous rule in the third context. Keep the union of the resulting
vectors $P_X$ over the permitted populations. This uses no adjacency
assumptions within the permitted lists.

Fix a nonnegative weight $w_i=\alpha+\beta t_i$ and introduce
$$
z_p=\mathbb E\frac1{|X|}\sum_{i\in X}w_i1_{D(i)=p}
\quad (p\in P_X).
$$
Here the expectation is over the two orders of the tens. Use weights
$t_i,10-9t_i$ separately, or just 1 in the unweighted version.
Every $z_p$ lies in $[0,10]$. Require
$$
|X|\sum_{p\in P_X}z_p pp^\top
= \mathbb E\sum_{i\in X}(\alpha+\beta t_i)D(i)D(i)^\top.
$$
The unweighted matrix on the right is the count block of
[the scalar neighborhood Gram](joint_neighbors.py). The part weighted
by $t_i$ is the Gram of $\sum_{i\in X}D_j(i) f_i$ for each slot $j$,
multiplied by ten, by orthogonality in $X$. The existing neighborhood
vectors give these sums. We can drop the last slot of each outside
context since the total degree there is a linear combination of the
class indicators at $X$. The identities work over both fields and in
every dimension.

Use [joint_degree_lists.apply(s)](joint_degree_lists.py) after the
population lift. For $13\le q\le14$ with $h=0$ there are 1,082
possible vectors at a ten and 1,472 at the eleven. Run
`python3 -B -S control_degree_lists.py` to check the list by independent
multiset selection and the matrix identities on synthetic samples
of all vectors. This finite check concerns the counting formulas only.
