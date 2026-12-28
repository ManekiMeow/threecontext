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
