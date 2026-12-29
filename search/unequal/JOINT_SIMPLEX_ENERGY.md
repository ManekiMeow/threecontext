# Coupling the projected root to the simplex columns

[Implementation](joint_simplex_energy.py) and [direct integer controls](control_simplex_energy.py).
Use a maximal triangle-free extension and the [simplex notation](JOINT_SIMPLEX.md).
These conditions apply in each direction, in all dimensions and over
both fields, with unrestricted positive probabilities. Work first
at one root $x$. Scale by ten and average with the usual degree
indicator for scalar coordinates.

## Group energies

Write $V=P_B f_x$ and $z_{ij}=|g_i^*g_j|^2$. For $b\in S$ put
$\alpha_b=(f_b,f_x)$, using real parts. Partition the neighbors of $b$
in $A,C$ by the groups $G=(A,h),(C,k)$ from the simplex construction,
plus the separate singleton $x$. Let
$$
\lambda_{bG}=\sum_{y\in G}z_{by},\qquad
E_G=\sum_{b\in S}p_b\lambda_{bG},\quad
D_G=\sum_{b\in S}\alpha_b\lambda_{bG},\quad
U_G=(V,P_G R).
$$
Include a remainder with $\lambda_{b*}=1-\sum_G\lambda_{bG}$, nonnegative
because $P_A f_b\perp P_C f_b$. For the remainder use $E_*,D_*$ only.
Then $\sum E_G=\|R\|^2,\sum D_G=p_x$ with the remainder included.
No sign is assumed on $\alpha_b$ or $D_G$.
Since $\sum|\alpha_b|\le\sqrt{p_x}\|R\|\le1$, every new scalar
coordinate has modulus at most ten after scaling. This bound for
$U_G$ follows directly from contraction.

The $E_G$ are already in the simplex tables. For $G$ of multiplicity
one, $D_G=U_G$, since only one $b\in S$ contributes at each $y\in G$.
Indeed
$$
(P_b f_x,P_y f_b)=\alpha_b z_{by}
$$
by the rank-one formulas, also for complex vectors. For $G=\{x\}$
we have $U_x=\|V\|^2$. Eliminate one $U_G$ per side by
$$
\sum_h U_{Ah}=(P_A V,R)-\|V\|^2,\qquad
\sum_k U_{Ck}=(V,P_C R).
$$
If $m=1$ also $D_x=\|V\|^2$.

Use the PSD matrix with diagonal $E_G$, zero off-diagonal entries
and one additional column with entries $D_G$ and diagonal $\|V\|^2$.
For each $b$ take a direct sum over $G$ of the vectors
$\sqrt{\lambda_{bG}}f_b$ in separate slots, with last vector the
concatenation of $\sqrt{\lambda_{bG}}P_b f_x$. Add over $b$. The
code also multiplies this block by $m$.

## Enlarged ordinary and simplex Grams

Append $f_x,V$ to the first enlarged [ordinary matrix](JOINT_SIMPLEX_TWO.md).
The $f_x$ column pairs to zero with every original column.
For $V$ the only products not already in the base tables are
$(V,X_G^1)=U_G$. For the second enlarged matrix append
$f_x,P_A V$ instead. For each $C$ group use $P_C V$ with the
$C$ columns in one more Gram. These three matrices use scale 100
to match [the incidence projections](JOINT_INCIDENCE.md).

In the spread matrix let $J=(P_x\otimes I)L$ and append $J,H$
to $L-J$ and the grouped columns. The projections of the spread
columns onto the $x$ slot vanish. The required products are
$$
\begin{aligned}
\|J\|^2 &=m E_x-p_x,\qquad (J,H)=m D_x-\|V\|^2,\\
(H,L-J)&=(m-1)p_x-(H,J),\\
(H,Y_G^1)&=mD_G-U_G.
\end{aligned}
$$
These follow by expanding $w_b\cdot w_c=m[b=c]-1$ and the
rank-one identity. All other entries use the old simplex tables.

## Two more diagonal coordinates

Write $q_D(b)=\|P_Dg_b\|^2$ for $D=A,C$ and
$q_*(b)=1-q_A(b)-q_C(b)$. Add
$$
Z_D=p_x\sum_{b\in S} z_{xb}q_D(b)
$$
for $D=A,C$ and obtain the remaining value by $Z_*=\|V\|^2-Z_A-Z_C$.
Each belongs to $[0,1]$ before scaling. If $m=1$ they require no new
coordinates since $Z_D=\|P_D V\|^2$ for $D=A,C$.

For $m>1$ set $H_D=(P_D\otimes I)H$. Retain the Gram of $H,J,L-J$,
the sums $Y_A^1,Y_C^0,Y_C^1$ over the positive multiplicities, and
$H_A,H_C$. Then
$$
(H,H_D)=\|H_D\|^2=m Z_D-\|P_D V\|^2,\qquad
(H_A,H_C)=-(P_A V,P_C V).
$$
Indeed at each $b$ the two opposite projections of $P_b f_x$
are orthogonal. Also $(H_A,J)=(H,J)$ and $(H_C,J)=0$.
Against the group sums on their own side the products are unchanged
from $H$, and $(H_D,L-J)=(H,Y_D^1)$. For opposite sides the
diagonal terms at a common $b$ again vanish by triangle freedom, giving
$$
\begin{aligned}
(H_A,Y_C^0)&=(P_A V,T)-p_x,\\
(H_A,Y_C^1)&=-(P_A V,P_C R),\\
(H_C,Y_A^1)&=-(P_C V,P_A R).
\end{aligned}
$$
The first line uses maximality to identify the unlabelled sum
as $\psi-T$. Both tensor matrices use the simplex denominators.

## Exchanging the center

Sum $D_x$ over $x\in A$. This equals the corresponding reversed
sum by edge symmetry. With $x$ included in its own side,
$$
\sum_{x\in A}\sum_{G\subseteq D}D_G
=\sum_{b\in B}p_b q_D(b) \qquad(D=A,C),
$$
since $\sum_{x\sim b}\alpha_b=p_b$. For $D=A,C,*$ we have
$$
\sum_{b\in B}\frac{p_b q_D(b)}{d_A(b)}
\le\sum_{x\in A} Z_D
\le\frac19\sum_{b\in B} q_A(b)q_D(b).
$$
At each $b$, Cauchy on the $d_A(b)$ entries of the state equation
gives $\sum_{x\in A}p_x z_{xb}\ge p_b/d_A(b)$.
The upper bound uses $p_x\le1/9$ term by term. All right and
left sides are earlier spectral or incidence entries. Multiply
the root averages by their context sizes when exchanging the center.

## Edge covariance at no extra coordinates

There is another use of $D_x$ in a different family of moments.
Write $X_b=10 f_b^* f_x$, $t_i=10p_i$, $q=\sum_{b\in S} z_{xb}$ and
$M=\sum_{b\in S}t_b$. For the column $u_b=(z_{xb},X_b,t_b)^\top$
we have $\sum_{b\in S}u_b=(q,t_x,M)^\top$. Hence
$$
m\sum_{b\in S}u_b u_b^*
-\begin{pmatrix}q\\t_x\\M\end{pmatrix}
 \begin{pmatrix}q&t_x&M\end{pmatrix}
=\sum_{b<c\in S}(u_b-u_c)(u_b-u_c)^* \succeq 0 ,
$$
identically zero at $m=1$. Take real parts of the matrix after
multiplication. In particular the second diagonal uses
$|X_b|^2$ inside the sum. The first two coordinates use only
the spectral, wedge and path moments besides
$\sum_b z_{xb}\operatorname{Re} X_b=10 D_x$. The last coordinate is appended
if the [rectangle covariance](JOINT_RECTANGLE_COV.md) model
already includes $\sum_b t_b \operatorname{Re} X_b$. Optionally require this
coordinate with `force_mass=True`. When it is present for every
degree of a given order also impose
$\sum_x\sum_b t_b X_b=\sum_b t_b^2$ by the state equation at $b$.

## Reproduction

After `blocks = joint_simplex.apply(s)` and
`extra = joint_simplex_two.apply(s, blocks)` use
`joint_simplex_energy.apply(s, blocks, extra)`. Set
`projections=False` to omit the $Z$ coordinates and
their tests. Run **python3 -B -S control_simplex_energy.py**
to check the added entries directly from event vectors, and
verify the complete assignments on H33 and its two labelled refinements.
