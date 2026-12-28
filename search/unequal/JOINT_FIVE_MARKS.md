# Conditional probabilities and projections for degree five

[Rows](joint_five_marks.py) · [Exact controls](control_five_marks.py) · [Directional cases](JOINT_FIVE.md) · [Seven root marks](JOINT_EDGE_TOTALS.md)

Consider one of the seven nonempty [directional cases](JOINT_FIVE.md) with all degrees in $[3,5]$. Work over either field in any dimension, with positive probabilities and a maximal triangle-free extension at $(10,10,11)$. Call `joint_five_marks.apply(s, case, fixed=None, edges=None)` on the model for that exact branch. It appends equations, nonnegative linear forms and Gram blocks without adding coordinates. For `34` there is no count to mark.

## Multiply before averaging

Write $N_g$ for the number of events in family $g$. For each active family separately, use $L=N_g-1\ge0$. If its count is fixed at $k$, use $L=N_g-k=0$ instead. For each local order $A,B,C$ of sizes $o=(a,b,c)$, sample a uniform event $i$ in $A$ and put the indicator $I_i$ of its ordered degree $d=(d_B,d_C)$ inside every average. Average physical context orders uniformly among those giving $o$. Interchanging $B,C$ swaps all list labels, so use one representative of each simultaneous exchange of target sizes and degrees.

Use $f_i$ with $\|f_i\|^2=p_i$, where the $f_i$ in each context sum to $\psi$. Write $P_B,P_C$ for the projections onto the spans of the two neighbor lists of $i$. They are mutually orthogonal by triangle freedom, including when some allowed edges have zero overlap. Use the same seven marks as in [the edge total identities](JOINT_EDGE_TOTALS.md),
$$
(1,T,T^2,M_B,M_C,Z_B,Z_C),\qquad
T=10p_i,\quad M_J=10\|P_J\psi\|^2,\quad Z_J=10\|P_Jf_i\|^2.
$$
Write $r,t,h,m,n,u,v$ for their averages weighted by $I_i L$. For a mark $W_i$, compute its product with $N_g$ by
$$
I_iW_i N_g=I_iW_i\mathbf 1_{i\in g}
   +\sum_{H\in\{A,B,C\}}\sum_{j\in H,\ j\ne i}I_iW_i\mathbf 1_{j\in g}.
$$
[The pair tables](joint_edge_totals.py) give the last sums after multiplication by $a-1,b,c$ respectively. The three partner degrees have target orders $(B,C),(A,C),(A,B)$ respectively. Apply [the family test](joint_five.py) in exactly these orders, including both Y and Z for a double five in a ten. Add the first term to restore the missing root and subtract the threshold times the original root mark.

For a partner in $B$ its pair table does not supply $Z_B$. Omit $u$ whenever such a partner can contribute to the count for the selected root class. Apply the same rule to $v$ for partners in $C$. All other marks are available, even when a partner belongs to a list. For a fixed count equate each available product with $L$ to zero. If the number of contacts between the tens is fixed, [count from either endpoint](JOINT_EDGE_TOTALS.md#exact-identities-for-arbitrary-sizes) to impose all seven equalities for that total. The endpoint outside a given projection target always supplies the needed projection mark.

## Nonnegative count slack

For $L=N_g-1$ the first matrix is the average outer product of $(1,T)$ with weight $I_iL$,
$$
\begin{pmatrix}r&t\\ t&h\end{pmatrix}\succeq 0.
$$
Set $P_0=1-P_B-P_C$. The state products $\langle P_J\psi,P_J f_i\rangle$ are $p_i,p_i,-p_i$ in sectors $B,C,0$ by the state sum. Use the state vector with a minus sign in sector 0. If neither projection mark is available, take ten times the weighted real Gram of
$P_B\psi,P_C\psi,-P_0\psi,f_i$. This gives
$$
\begin{pmatrix}
 m&0&0&t\\
 0&n&0&t\\
 0&0&10r-m-n&t\\
 t&t&t&t
\end{pmatrix}\succeq 0 .
$$
For each available projection, separate that sector. For example, with $u$ available take ten times the Gram of $P_B\psi,P_B f_i$, giving $\left(\begin{smallmatrix}m&t\\t&u\end{smallmatrix}\right)$. Delete the first state column from the larger Gram and replace the last vector by $(1-P_B)f_i$, with bottom entry $t-u$. Likewise separate $C$ if $v$ is available. If both are known the remaining bottom entry is $t-u-v$.

The scalar rows follow from these pointwise inequalities, always with weight $I_iL$.

* For the [degree-dependent upper bound](JOINT_SCREEN.md#event-and-pair-bounds) $P/Q$ use $P-QT\ge0$ multiplied by $1,T$. For a ten-event source also use [the floor](TT_HIGH_STRICT.md) $9000T-2431\ge0$ multiplied by $1,P-QT$.
* For a list of $k$ events in size $s$, use $10\max(0,k+9-s)\le 9 M_J\le10 k$. Both follow from $9p_j\le1$ by summing inside and outside the list. When $s=10$, the [two-step inequality](MIXED_HIGH.md) gives $9T+3M_J\le5\max(1,\ell-1)$, where $\ell$ is the number missed in the other direction.
* For each sector $J=B,C,0$, let $k_J$ be $d_B,d_C,b+c-9-d_B-d_C$ respectively, capped at nine. Put $M_0=10-M_B-M_C$, $Z_0=T-Z_B-Z_C$. Then $9M_J\le10k_J$ even for $J=0$ by the list lower bounds. Each $k_J$ is positive by [strict expansion](SHIFTED_HALL.md). Cauchy gives $T^2\le M_J Z_J$, hence $9T^2\le10k_J Z_J$. Use the individual row for every separated sector. For the remaining sectors divide by $k_J$ and sum, clearing denominators. Their sum of $Z_J$ is exactly the squared norm used for the last Gram entry, on the same scale.

## Checks

Run `python3 -B -S control_five_marks.py`. The three realizations are H33 and its asymmetric and all-unequal refinements. They have different sizes from the target. For testing class membership the point context plays the role of the eleven and the two line contexts play the tens. Use degree thresholds $(4,3,2),(5,4,3),(8,4,4)$ for X,Y,Z respectively on the three examples. Compare all available weighted products to direct physical counts, including the correct fixed count and the fixed count increased by one. Test the actual line-to-line contact totals and check every resulting Gram with integer elimination. The special 31-event floor and two-step conditions are disabled on these examples and the [general sector cap](MODEL.md#coverage) is used instead. Rational local examples exercise all projection-availability patterns and the 31-event scalar inequalities separately. These local examples make no claim of joint realizability.

On the preliminary numerical Y and Z solutions, each single-family test adds 93 scalar inequalities and 24 positive semidefinite blocks. In Y a ten-event root of degree $(3,4)$ has weighted list mass $n\approx-0.01802$ and a two-column Gram minimum eigenvalue about $-0.01832$. In Z an eleven-event root of degree $(3,4)$ has $30r-9m\approx-0.14303$, and a ten-event root of degree $(4,3)$ has a probability moment Gram minimum eigenvalue about $-0.001129$. These are diagnostics on approximate shifted solutions. Neither is an infeasibility certificate.

## Recovering a projection by reversing a mixed contact count

The separate optional function `joint_five_marks.contacts(s)` uses a ten-event root $i\in A$ with ordered degree $d$ towards $B,C$, where $B$ has ten events and $C$ eleven. It only requires degree at least three out of $C$ in both directions. For $H=A,B$ take the weight
$$
L_H=E_{HC}-3c=\sum_{j\in C}(d_H(j)-3)\ge0,\qquad c=|C|.
$$
For each choice of $H$, form the seven averages from the first section with $L=L_H$. In the sum over $C$, weight the pair with $j$ by $c(d_H(j)-3)$ to account for the sampling denominator. This gives all but the last mark. The last mark $Z_C$ is hidden in precisely this pair table.

To compute $v$ only, reverse the count. The following identity is pointwise.
$$
L_H=\sum_{j\in H,\ j\ne i} (d_C(j)-3)
    +3(|H|-c)+\mathbf 1_{H=A}(d_C(i)-3).
$$
Every partner in that sum is outside $C$, so its pair table includes $Z_C$. Multiply the pair average by $|H|-\mathbf 1_{H=A}$ and add the last two terms times the original degree-restricted average of $Z_C$. This procedure gives all marks at the same weight $I_i L_H$. In particular the following two Grams, using the $C$ and complementary sectors above, are available without new coordinates.
$$
\begin{pmatrix}n&t\\t&v\end{pmatrix}\succeq0,\qquad
\begin{pmatrix}10r-m-n&t\\t&t-u-v\end{pmatrix}\succeq0 .
$$

The implementation strengthens both matrices while keeping the same coordinates. Once the total $v$ is known, return to the pair table of $i,j$ with $j\in C$. Perform the following operations separately in each summand, with weight $d_H(j)-3$ and the same sampling factor $c$.

* On an edge $ij$, project both columns of the first Gram away from the single event $j$. For $P_j$ the projector onto its ray, subtract the Gram of $f_j,P_j f_i$ with scale ten. Its entries are exactly the partner diagonal, real pair product and directed edge energy. Leave both columns unchanged on nonedges. The result is a Gram with the marked list member removed whenever present.
* Append $P_0 f_j$ to the second Gram. This is zero on edges. On a nonedge $P_C f_j=0$ by orthogonality within $C$, so $P_0f_j=f_j-P_B f_j$. The projection onto the root's $B$ list sees only its intersection with the partner's list. The [pair projections](../degree30/projections.py) give all three entries of this new column. In order, before weighting and taking the real part, these are
  $$
  10\big(\langle P_B\psi,f_j\rangle-p_j\big),\qquad
  -10\langle f_i,P_B f_j\rangle,\qquad
  10\big(p_j-\|P_B f_j\|^2\big).
  $$
  In the middle entry $\langle f_i,f_j\rangle=0$ on a nonedge.

The controls use the actual point context for $C$. Its members see at least three events on each side in all three realizations. They check all seven marks for both choices of $H$ against the actual physical edge totals before averaging. This also tests the sign of the correction $3(|H|-c)$, since the line contexts are larger than the point context in these controls. Direct sums over the integer event Grams check the six changed entries in each pair of matrices. In total 312 scalar comparisons and 48 positive semidefinite checks pass.

For each of Y, Z, XY and XZ this adds twelve matrices of order two and twelve of order three. The most negative eigenvalues on the preliminary numerical solutions were as follows.

| Case | $d$ | $H$ | Sector | Least eigenvalue |
|---|---|---|---|---:|
| Y | $(3,3)$ | $A$ | Complement with projected partner | $-0.002777$ |
| Z | $(5,3)$ | $B$ | $C$ after removing the partner | $-0.001068$ |
| XY | $(3,3)$ | $A$ | $C$ after removing the partner | $-0.001583$ |
| XZ | $(3,3)$ | $A$ | $C$ after removing the partner | $-0.004404$ |

These are diagnostics on shifted solutions, with a reduced set of Gram blocks for XY and XZ. The Y and Z violations involve different root degrees from the count violations above. The tests justify further checks on all four cases. They do not prove any exclusion.
