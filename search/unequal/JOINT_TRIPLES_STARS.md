# Matching two-edge path counts with a root mark

The [outside-deficit test](JOINT_TRIPLES_OUTSIDE.md) suggests following
the mass of one list throughout the pair data. In fact there are linear
**equalities** with no triple variables and no assumption on minimum degree.
They work for any sizes and in every dimension over either field.
Use [joint_triples_stars.apply(s)](joint_triples_stars.py)
after `unequal.build`.

In physical order $(A,B,C)$ of sizes $(a,b,c)$, fix $i\in A$ with ordered
degrees $d=(d_B(i),d_C(i))$. Write $m_B(i,z)$ for the number of common
neighbors of $i,z$ in $B$. Double-count the paths from $i$ through $B$
to a distinct event in $A$, then the paths from $i$ through $B$ to $C$.
The two counts satisfy
$$
 \sum_{j\in A\setminus\{i\}}m_B(i,j)
    =\sum_{y\in N_B(i)} (d_A(y)-1),\qquad
 \sum_{z\in C} m_B(i,z)
    =\sum_{y\in N_B(i)} d_C(y).
$$

Multiply each identity by each of
$$
 M_B(i)=10\sum_{u\in N_B(i)}p_u,\qquad
 M_C(i)=10\sum_{u\in N_C(i)}p_u.
$$
Also multiply the first identity by $10\|P_C f_i\|^2$, where
$f_i=\sqrt{p_i} g_i$ and $P_C$ projects onto the context.
All these marks are evaluated at the same **physical** root $i$
on both sides before averages are taken. This keeps correlations
with both its degree class and its path counts.

For each $d$ insert its indicator and average over $i$ and physical
orders. The first left side uses the $(i,j)$ pair average times $a-1$.
The second uses $(i,z)$ times $c$, in order $(A,C,B)$ with degree
$d$ and the indices of the list masses both reversed. The two right
sides use the $(i,y)$ edge profiles times $b$.

The mass of a list is the sum of its marked cell diagonals together
with the partner diagonal if it belongs to the list. The projection
mark sums entries of the Gram of $f_i$ projected onto those cells
of $C$ that meet its list. All other components of $P_C f_i$ vanish
by support. The two marks of each profile in the first identity are
outside $C$, so these cell projections are available on both sides.

## The last event of the path

There is a vector version. Put $S_X(i)=\sum_{y\in N_X(i)}f_y$.
The same two path counts, assigning each path the vector at its last
event, give
$$
 \sum_{j\in A\setminus\{i\}}m_B(i,j)f_j
   =\sum_{y\in N_B(i)} (S_A(y)-f_i),\qquad
 \sum_{z\in C}m_B(i,z)f_z=\sum_{y\in N_B(i)}S_C(y).
$$
Take ten times the real inner product of the first identity with
$S_B(i)$, $S_C(i)$ and $P_C f_i$. Test the second identity against
$S_B(i)$ in the same way. These tests are signed equalities.
The left sides use the last marked event directly. In the $(i,y)$
edge profile the $A$ cell seen only by $y$ gives $S_A(y)-f_i$.
The $C$ cell seen only by $y$ gives $S_C(y)$, since $i,y$ have no
common $C$ neighbor by triangle freedom. Missing cells give zero.
Use the same degree indicators and sample counts as for the scalar
tests. There are nine equalities per root degree per order.

Run `python3 -B -S control_triples_stars.py`. The control sums over the
actual labeled paths, using integer probabilities after a common scaling
and direct squared overlaps for the projection mark. It checks each side
of every equation separately on H33 and both unequal splits.
