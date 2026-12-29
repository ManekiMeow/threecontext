# Orthogonal components of the probability deficit

[tt_high_residual.py](tt_high_residual.py) provides optional pair
inequalities for the [joint model](JOINT.md), independent of sizes,
dimension and any minimality assumptions. They hold for positive
real or complex events in any triangle-free extension. The key is
to use products of deficits **inside** the averages. Even a pair
of moderately large mean deficits can have a tiny mean product.

Call `tt_high_residual.apply(s)` after `joint.extend`. At
$(10,10,11)$ with degrees three or four, this adds 1,833 unknowns,
120 equations and 414 PSD blocks. There are 210 blocks of order
nine and 204 of order six. Use `complement=True` to append the
complementary blocks, adding another 611 unknowns, 48 equations
and 414 blocks. The alternative `mode="arrows"` requires no new
coordinates and adds 4,176 order-three blocks before deduplication,
twice as many with the complementary option.

## The components

Take $i$ in $A$, with state-weighted vectors $f_i$ of probability
$p_i$ and deficit $\delta_i=1-9p_i$. Each context sums to the
unit state $\psi$. Use the full orthogonal projections $P_X$ and
write $S_X(i)=\sum_{k\in N_X(i)}f_k$.

Split the state and a signed multiple of $f_i$ into three cells,
using the following columns.

| $\ell$ | $N_{i\ell}$ | $Z_{i\ell}$ |
|---|---|---|
| $B$ | $S_B(i)$ | $3P_Bf_i$ |
| $C$ | $S_C(i)$ | $3P_Cf_i$ |
| $0$ | $\psi-S_B(i)-S_C(i)$ | $-3(f_i-P_Bf_i-P_Cf_i)$ |

Distinct cells are orthogonal. Indeed $P_X f_i$ belongs to the
span of the neighbors of $i$ in $X$, and the two neighbor spans
are orthogonal by triangle freedom. The last cell is in their
orthogonal complement. Each within-cell product
$N_{i\ell}^*Z_{i\ell}=3p_i$ follows by the state equation.
Put $R=N-Z$. Then
$$
\sum_\ell\|N_{i\ell}\|^2=1,\qquad
\sum_\ell\|Z_{i\ell}\|^2=9p_i,\qquad
\sum_\ell\|R_{i\ell}\|^2=\delta_i,\qquad
\sum_\ell R_{i\ell}^* Z_{i\ell}=0 .
$$
For a partner $j$ in $A$ keep all three cells. For $j$ in $B$
keep the $C$ cell and merge the others by taking cell zero minus
cell $B$ in both columns. This replaces the last two entries by
$\psi-2S_B(i)-S_C(i)$ and $-3(f_i-P_C f_i)$, now available on
the pair. The four summed identities still hold, and the merged
cell has product $6p_i$. Do the corresponding construction at $j$,
merging the cell for $A$ with its last cell if $j\in B$.

Thus for **any** cell signs $s_\ell$,
$$
U_i(s)=\sum s_\ell R_{i\ell},\qquad
V_i(s)=\sum s_\ell Z_{i\ell}
$$
are orthogonal with squared norms $\delta_i,1-\delta_i$.
For example one choice gives $V_i=3(2P_C-I)f_i$ and
$U_i=\psi-2S_B(i)-V_i$. This is the error in aligning the
reflected event with the corresponding sign row.

## Bessel inequalities

For a fixed ordered pair let $X_i=U_i(s)$ with squared norm
$w_i=\delta_i$. In the complementary option use also
$X_i=V_i(s)$ with $w_i=1-\delta_i$. For any signs $t$ at $j$,
the following matrix is PSD, with real parts taken after the
complex products.
$$
\begin{pmatrix}
1 & 10(X_i,U_j(t)) & 10(X_i,V_j(t))\\
10(X_i,U_j(t)) & 100 w_i\delta_j & 0\\
10(X_i,V_j(t)) & 0 & 100 w_i(1-\delta_j)
\end{pmatrix}.
$$
For positive $w_i$ this is the Gram of $X_i/\sqrt{w_i}$ and
$10\sqrt{w_i}$ times the two orthogonal partner vectors.
For zero $w_i$ it is diagonal. Average with the pair-profile
indicator, using the existing moment of $100p_ip_j$. This gives
the order-three version. The last sign at each endpoint may be
fixed positive by congruence.

## A single rescaled Gram for all signs

Take the entire lists
$$
(R_{i\ell}/\sqrt{\delta_i})_\ell,\quad
(10\sqrt{\delta_i}R_{j\ell})_\ell,\quad
(10\sqrt{\delta_i}Z_{j\ell})_\ell.
$$
For $\delta_i=0$ replace the first diagonal block by three entries
$1/3$, merged to $1/3,2/3$ when using two cells. Everything else
is zero. The complementary block uses $Z_{i\ell}/\sqrt{1-\delta_i}$
and weight $1-\delta_i$ at $j$. Compressing the three lists by signs
recovers every order-three test.

The source-to-partner products are in the original pair Gram.
For the remaining entries take new coordinates on every unmerged
neighbor cell, averaged with the ordered pair-profile indicator.

| Coordinate | Quantity before averaging |
|---|---|
| `source_r` | $\|R_{i\ell}\|^2/\delta_i$ with the zero convention above |
| `source_z` | $\|Z_{i\ell}\|^2/(1-\delta_i)$, only for the complementary option |
| `target_n` | $\delta_i\|N_{j\ell}\|^2$ |
| `target_z` | $\delta_i\|Z_{j\ell}\|^2$ |

All lie in $[0,1]$. The source lists are orthogonal and their squared
norms sum to one. The target coordinates sum over cells to $\delta_i$
and $\delta_i(1-\delta_j)$ respectively, fixing the last entries.
The complementary target values follow by subtraction from the
unweighted moments. For a single target cell use the identities
$$
(N,Z)=3p_j\text{ or }6p_j,\qquad
\|R\|^2=\|N\|^2-2(N,Z)+\|Z\|^2,\qquad
(R,Z)=(N,Z)-\|Z\|^2
$$
under the same weight. Thus each additional PSD uses only three
new entries per retained cell, four with the complementary test.
Unused contexts can be interchanged along with the corresponding
cells, with both marked events retaining their roles.

## Matching the new coordinates

Average over physical orders of sizes $(a,b,c)$, a uniform mark
$i\in A$ and a uniform partner $j$ among the other $a-1$ marks
in $A$ or the $b$ in $B$. The following equalities are imposed
at fixed ordered degrees of $i$, and also with $B,C$ exchanged.
Use `match=False` to omit them.

For the $C$ cell, each normalized source diagonal $L_i$ is
independent of $j$. Compare its average over both partner sets.
Restricting to adjacent partners in $B$ gives sum $d_B(i)L_i$.
For the complementary list $L_i=\|P_C g_i\|^2$ with unit event
$g_i$, also a known root coordinate. With $m_X(i,j)$ the common
neighbor count in $X$, use
$$
\sum_{j\in A-\{i\}}m_B(i,j)L_i
=\sum_{y\in N_B(i)}(d_A(y)-1)L_i .
$$

Write $M_j=\|S_C(j)\|^2$. Expanding it by the endpoint $y\in C$
gives three identities for `target_n`, after multiplying by
$\delta_i$.
$$
\begin{aligned}
\sum_{j\in A-\{i\}}M_j&=\sum_{y\in C}p_y(d_A(y)-1_{i\sim y}),\\
\sum_{j\in B} M_j&=\sum_{y\in C}p_y d_B(y),\\
\sum_{j\in N_B(i)}M_j&=\sum_{y\in C}p_y m_B(i,y).
\end{aligned}
$$

Finally take $i\in A$ as the second mark. The weight supplied
by the first marks is
$$
\sum_{j\in A-\{i\}}\delta_j=a-10+9p_i,\quad
\sum_{j\in B}\delta_j=b-9,\quad
\sum_{j\in N_B(i)}\delta_j=d_B(i)-9\|S_B(i)\|^2.
$$
Multiply all three by $M_i$ and the middle one also by
$9\|P_C f_i\|^2$. The [joint spectral](JOINT_SPECTRAL.md)
and [incidence](JOINT_INCIDENCE.md) moments provide all resulting
root products. Multipliers $a-1,b,c$ convert the appropriate
partner averages to sums.

## Direct tests

Run **python3 -B -S tt_high_control.py**. The [control](tt_high_control.py)
forms the physical cells in the original event basis before merging
any of them. It computes the rescaled blocks directly, compresses them
by all independent signs, and compares every entry of both versions
to the generated linear forms exactly. The new scalar coordinates
are separately assigned by the labeled event formulas. All matching
equations and PSD tests are checked with integers.

| Positive realization | Matching equations | Order-three blocks | Rescaled blocks |
|---|---:|---:|---:|
| H33 $(9,12,12)$ | 42 | 152 | 20 |
| Split $(10,13,13)$ | 154 | 1,576 | 202 |
| Split $(10,20,21)$ | 364 | 4,544 | 644 |

Both choices of source list are included in these counts.
