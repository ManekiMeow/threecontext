# Rooted moments and class counts

[These tests](joint_neighbor_root.py) use the
[neighborhood-frame quantities](JOINT_NEIGHBOR_FRAME.md).
They introduce no new variables. Use `joint_neighbor_root.apply(s)`
with the same degree grouping options. No prior neighborhood step
is needed. For the degree-three-and-four problem at 31 events the
extension adds 32 equations and matrices of order 31, 31 and 37.

Fix a physical context $A$ and put $M_X(i)=\sum_{k\in X,\ k\sim i}t_k$
for $i\in A$ and $X\ne A$. As before, $D_V(i)$ counts the neighbors
of $i$ in class $V$ of a different context. For each such full class
$V$ we have
$$
\sum_{i\in A} M_X(i)D_V(i)
=\sum_{k\in X,\ j\in V} t_k |N_A(k)\cap N_A(j)|.
$$
The equality holds by expanding the left side, including $k=j$ when
possible. Calculate the left by marking the ordered edge $i,j$ and
summing $t_k$ over the cells of neighbors of $i$, **including** $j$
if in $X$. On the right give a repeated endpoint $k=j$ multiplier
$d_A(k)$. This is exactly the product of a neighbor mass column with
a count column in the [scalar Gram](joint_neighbors.py) summed over
classes of $X$. Doing both counts retains the far endpoint's mass
when one endpoint's two degrees are fixed.

Next write $B,C$ for the other contexts in physical label order. Sum
over $i\in A$ the scalar Gram of the following columns.

* For each class $U$ in $A$, use the four entries
  $1_{i\in U}(1,t_i,M_B(i),M_C(i))$.
* For every class $V$, take the population count $n_V$ held constant
  as $i$ varies. For classes outside $A$ take $D_V(i)$ as well.
  Omit the last class of each source in both lists.

The leading blocks are the [rooted mass moments](JOINT_INCIDENCE.md)
summed within classes, with zero entries between distinct classes.
For mixed products with $n_V$, use
$n_U n_V$ and $m_{(U,X)}n_V$ for $X=A,B,C$. For mixed products
with $D_V(i)$, retain the degree of the center when counting from
edges on the left of the identity above. The bottom block needs the
count products, $n_U q_{(V,A)}$ and the scalar neighbor count Gram.
A representative per size of $A$ suffices for necessary conditions.

Finally take the Gram of $Y_{(U,X)}$ for all classes and targets,
$10\psi$ and $10n_V\psi$, dropping the last class of each source.
The extra terms use $10m_{(U,X)}n_V$ and $100n_U n_V$.
All the quantities above are averaged over physical orders preserving
sizes after forming products. The tests apply to real and complex
events of arbitrary positive probabilities in all dimensions.

Run `python3 -B -S control_neighbor_root.py` to check the equations
and compare every matrix entry with direct vectors and counts on H33
and its two splits.
