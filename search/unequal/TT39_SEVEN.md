# The nineteen-square endpoint needs the two low events to be adjacent

In the [39-edge setting](TT39_BOUND.md), one degree three and nine
degree fours per side, **if the two degree-three events are nonadjacent,
there are at most eighteen squares**. This applies to every
triangle-free extension of two positive tens, over either field,
with arbitrary probabilities, dimension and third size.

## A correction to the reflection inequality

Use $W=J/2-H$, $A=\sqrt{WW^T}$, $B=\sqrt{W^TW}$ and choose balanced
real factors $UV^T=W$, $UU^T=A$, $VV^T=B$ by singular value
decomposition. Let $p,q$ be the row and column probabilities. Write
$L,N$ for the matrices of normalized event vectors, with state phases.
The [reflection identity](../../exclusions/14-pair-reflection.md) gives
$$
E=L\operatorname{diag}(\sqrt p)U-R_C N\operatorname{diag}(\sqrt q)V,
\qquad \|E\|_F^2=p\cdot\operatorname{diag}A+q\cdot\operatorname{diag}B-3.
$$
Since $R_C\psi=\psi$, the state component of $E$ satisfies
$E^*\psi=U^Tp-V^Tq$. Use the two-column matrices
$X=[\mathbf1,e_x]$, $Y=[\mathbf1,e_y]$ with $x,y$ the two low events.

Take either side with probability $1/2$. On the row side omit row $o$
with probability $1-9p_o$, nonnegative and summing to one. Use the
analogous rule with $q$ on the column side. For the row side define
$$
\begin{aligned}
\theta &= 2\sum_{i\ne o}A_{ii}-27,\\
z &= 2(\mathbf1-e_o)^T(AX-WY),\\
K &= 2X^T AX-2X^TWY,\\
e &= [\mathbf1^T A^3\mathbf1-
 (\mathbf1+e_x)^T A(\mathbf1+e_x)]/4.
\end{aligned}
$$
Transpose all roles for the other side. Here $X^TWY$ is symmetric,
with entries $11,2,2,1/2-t$ in row order, where $t=H_{xy}$.

With expectation over both choices we have
$$
\mathbb E e=0,\qquad
\mathbb E P\succeq0,\qquad
P=\begin{pmatrix}9\theta&z\\z^T&K\end{pmatrix}.
$$
Indeed $A^3=WBW^T$ and $W^T\mathbf1=\mathbf1+e_y$ give the
cancellation. For the matrix assertion, the upper-left expectation
is $81\|E\|_F^2$. The lower-right expectation is the Gram matrix of
$Z=U^TX-V^TY$. The upper-right expectation is $9(E^*\psi)^*Z$,
because each row contributes with probability $9p_i$ when its side
is chosen, and similarly for columns. These form the Gram matrix
of $9E^*\psi$ and the columns of $Z$ after adding a nonnegative
amount at the upper left.

## Grouped moments

Thus some side and omitted event must have
$$
253000 e + (333,-296,-52)P(333,-296,-52)^T
           +(0,244,100)P(0,244,100)^T\ge0.
$$
Use this in place of the ordinary omitted trace inequality in the
[grouped moment system](TT39_BOUND.md). All terms are linear in
those variables. In particular with $T=A/4$ use
$e=16\mathbf1^TT^3\mathbf1-(\mathbf1+e_x)^TT(\mathbf1+e_x)$.
For $z$, twice the sum of the rows of $WY$ outside $o$ is
$(18+2\mathbf1_{o\ne x},3+2H_{oy})$.

For nineteen squares and $t=0$ take $D=7$ and all 69 omitted profiles
from that system without a scalar cutoff. Each gives a strict
contradiction. Run `python3 -B -S tt39_seven.py` for the
[integer checks](tt39_seven.py) of the [69 certificates](tt39_seven.json.gz).
The coordinate bound 100 is unchanged. Optional regeneration uses
`--generate`.
