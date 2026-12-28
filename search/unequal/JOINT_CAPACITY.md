# A three-scalar test at a common neighbor

This strengthens [the capacity inequalities](JOINT.md#counts-over-an-intermediate-event) without any new variables. It also gives an exact subtraction for a middle event with a two-element list. Use [joint_capacity.py](joint_capacity.py) after building the joint model. These conditions work for arbitrary sizes, probabilities and dimension over either field.

In physical order $(A,B,C)$ of sizes $(a,b,c)$, take distinct $y,z\in A$ with common neighbor $i\in B$. Let $d=d_A(i)$, $k=d_C(i)$ and
$$
U=c-|N_C(y)\cup N_C(z)|.
$$
Then $k\le U$. Use the three complex scalars
$$
\sqrt{t_i},\quad u_y=\sqrt{10}\,g_i^* f_y,\quad u_z=\sqrt{10}\,g_i^* f_z
$$
with real Gram entries. As usual $t_i=10p_i$, $g_i$ is the unit vector phased toward the state and $f_i=\sqrt{p_i}\,g_i$. Put $h=(d_B(y),d_C(y))$ and $x_{iy}=10\operatorname{Re}(f_i^*f_y)$.

## Thresholds for the middle degree

Keep the seven marks
$$
1,\quad t_i,\quad t_y,\quad x_{iy},\quad x_{iz},\quad
|u_y|^2,\quad\operatorname{Re}(\overline{u_y}u_z).
$$
Their sum with $h$ fixed over $k\le L$ minus that over $U\le L$ retains exactly the triples with $k\le L<U$. On the first side fix $y,i$. Write $q=d-1$, $w=|u_y|^2$. The sum over $z$ is
$$
(q,qt_i,qt_y,qx_{iy},t_i-x_{iy},qw,x_{iy}-w)
$$
by $\sum_{z\in N_A(i)}u_z=\sqrt{t_i}$. On the other side fix $y,z$, and let $J$ be the set of their common $B$ neighbors, $m=|J|$, $F_J=\sum_{i\in J}f_i$ and $P_J$ their projection. The sum over $i$ is
$$
(m,10\|F_J\|^2,mt_y,10(f_y,F_J),10(f_z,F_J),
10\|P_Jf_y\|^2,10(P_J f_y,P_J f_z))
$$
using real products. To use the averaged pair coordinates multiply the first set by $b$ and the second by $a-1$.

Use distinct copies of the first two Gram columns for each $h$, masked by the corresponding indicator. Two different classes have zero joint entries. Use a single third column $u_z$ for all classes. Its squared norm is the sum of those of the second columns, by exchange of $y,z$ on the retained triples. This gives a positive semidefinite matrix. For each class also sum $1,10-9t_i,10-9t_y,t_y-|u_y|^2$, which are nonnegative pointwise.

## Subtracting the degree-two part

In a **maximal** triangle-free extension, if $d=2$ then $k=U$. Every event in $C$ avoiding $y,z$ must see $i$, since otherwise a missing edge could be added. In the sums at $U=L$ one can therefore subtract all terms with $d=2,k=L$, at each fixed $h$. In these terms $u_z=\sqrt{t_i}-u_y$, so the eighth mark $|u_z|^2=t_i-2x_{iy}+w$ is available too. Use the complete three-by-three Gram at each $h$ separately and the four scalar tests above.

Run `python3 -B -S control_capacity.py`. The [control](control_capacity.py) checks maximality directly on H33 and both splits before checking the augmented systems on their exact Gram data. Both H33 and the smaller split have actual two-element lists.
