# Resolving transfer energy at a common event

[Tests](joint_path_energy.py) · [Real controls](control_path_energy.py) · [Complex identities](review_joint_path_energy.py)

The [path covariance](JOINT_SWAPPED.md#covariance-over-paths-between-distinct-contexts) introduces three moments of paths through a common event. These moments are coupled there by totals summed over both endpoints. Here we retain one endpoint class and use the actual projector at each middle event. No additional coordinates are needed. The conditions hold for positive realizations with a triangle-free extension over either field in any dimension.

In a physical order $A,B,C$ of sizes $a,b,c$ with $b\le c$, take $y\in B$, $z\in C$, $i\in N_A(y)\cap N_A(z)$. Use
$$
T=10p_i,\quad q_y=10 f_i^* f_y,\quad q_z=10 f_i^* f_z,\quad q=q_y+q_z .
$$
Keep the endpoint degrees in the order (towards the other endpoint context, towards $A$), clipping each at four. The path label retains both clipped pairs and the number of common middle events. At $b=c$ sort the pairs. For each label, sum over $i$ and average over uniform $y,z$ and all physical orders of the indicated sizes. Include the label indicator. Denote the resulting moments by
$$
(r,t,x,w,f,g,h)=
\left[1,T,\operatorname{Re}q,|q|^2/T,|q|^2,T\operatorname{Re}q,T^2\right].
$$
The last three are the existing `path_cov` coordinates multiplied by $2a$. For the fourth use the common cell $J$ in the $y,z$ profile. With $P_J$ its projection,
$$
\sum_{i\in J}|q|^2/T=10\|P_J(f_y+f_z)\|^2 .
$$
The first three are the cell count, diagonal and two marked products.

## Weighted transfer Grams

For $L(T)=m+nT$ use $10-9T\ge0$, and also [the floor](TT_HIGH_STRICT.md) $9000T-2431\ge0$ for a middle event in a ten at $(10,10,11)$. For every label the weighted real Gram of $(\sqrt T,q/\sqrt T)$ gives
$$
\begin{pmatrix}mt+nh&mx+ng\\mx+ng&mw+nf\end{pmatrix}\succeq0.
$$

## Resolving one endpoint

Fix the clipped class $H$ of $y$. Write $\sum_H$ for a sum over all edges $iy$ of this kind. Write $\sum_{H,z}$ for the additional sum over $z\in N_C(i)$ and let $k=d_C(i)$. For each edge, $\sum_z q_z=T$ by the state equation. Thus
$$
\sum_{H,z}T^2=\sum_H kT^2,\qquad
\sum_{H,z}T\operatorname{Re} q
 =\sum_H(kT\operatorname{Re}q_y+T^2).
$$
The first equation balances the second moment of the middle event separately by endpoint class. The second determines $\sum_H kT\operatorname{Re}q_y$. The [rectangle covariance](JOINT_RECTANGLE_COV.md) at the reversed edge gives $\sum_H T\operatorname{Re}q_y$, after summing exact degrees at $y$ with this clipped class. Consequently for either extreme $j$ of $k$ on the allowed edges in this class we have the full matrix
$$
\sum_H |k-j|\operatorname{Gram}_{\mathbb R}(1,T,q_y)\succeq0 .
$$
Indeed $|k-j|$ equals $k-j$ throughout or $j-k$ throughout. All other entries use ordered edge data including the second moment of $T$ and the squared modulus of $q_y$. If both extremes agree, the matrix enforces the missing mixed entry to be zero.

Finally subtract the mean $T/k$ of the transfers to $C$. This gives two scalar tests when both weights apply. For each weight,
$$
\begin{aligned}
0&\le\sum_{H,z}L(T)|q_z-T/k|^2/T\\
&=\sum_{H,z} L(T)|q|^2/T
 - \sum_H L(T)\big(k |q_y|^2/T+2\operatorname{Re}q_y+T/k\big).
\end{aligned}
$$
This identity follows by expanding the two squares and using $\sum_z q_z=T$. The first term uses $mw+nf$ on the selected labels. The second uses the directed edge energy $|q_y|^2/T$, the overlap square $|q_y|^2$, the edge moments and the same reversed rectangle covariance. All middle events have $k>0$ by the state equation. Clear denominators by the least common multiple of the possible $k$.

Average these equations and inequalities over physical orders. Multiply label averages by $bc$, edge averages by $ab$, and reversed rectangle averages by $b$. At $b<c$ repeat with $B,C$ exchanged. At $b=c$ count both endpoints on the label side, including twice when their classes agree. Double the edge side since exchanging the two physical contexts permutes the orders bijectively.

## Checks

Run `python3 -B -S control_path_energy.py` for H33 and its splits. Direct rational sums check all 343 moment entries, 28 balances, 49 upper-weight matrices, 28 variance sums and 46 degree-weighted edge matrices. The floor is disabled on these examples. The [formal complex example](review_joint.py) in `python3 -B -S review_joint_path_energy.py` checks the complex identities including the floor weights. Its form is indefinite, so this is only an algebra check.

On the preliminary shifted $XZ$ solution the largest absolute imbalance of the first equality was about $3.82$, with the eleven in the middle and endpoint class $(3,4)$. A degree-weighted edge Gram at this class had least eigenvalue about $-1.48$. These are discrepancies in a numerical proposal. The new rows require a separate exact certificate to establish any exclusion.
