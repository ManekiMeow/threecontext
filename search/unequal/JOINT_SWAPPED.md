# Incidence sums, paths and wedges with unequal context sizes

[joint_swapped.py](joint_swapped.py) transfers the five families in the
[second half of the 30-event audit](../audit30/MIDDLE.md) to the
[named-size model](MODEL.md). Use a positive realization over either field.
Let $g_i$ be unit, $f_i=\sqrt{p_i}g_i$, $t_i=10p_i$, $z_{ij}=|g_i^*g_j|^2$.
Write $P_X$ for projection onto the events in context $X$ and
$S_X(i)=\sum_{j\in N_X(i)}f_j$. Each context sums to $\psi$ in the $f$
vectors. The triangle-free graph may include edges with zero amplitude.

Fix a physical order $A,B,C$ of sizes $a,b,c$. Average all identities
over orders with those sizes. Indicators of the stated classes are inside
each average. Full sums over roots use $a$ times the root average. Full
sums over ordered pairs in $A$ use $a(a-1)$ times the pair average. Across
$A,B$ use $ab$. Relabelling an order permutes the corresponding **physical**
orders bijectively even when two of the sizes agree. Each Gram below is a
real Gram, taking real parts only after the complex inner products.

## Swapping the centre

Take $i\in A$ and $j\in J$ distinct. For $J=A$ use $X=B,C$, and for
$J=B$ use $X=C$. Form the scalar columns
$$
\sqrt{t_j},\qquad v_X=\sqrt{10}\,g_j^*S_X(i).
$$
Group by the common counts in the indicated contexts, the corresponding
degrees of $j$, and both degrees of $i$ clipped to the interval $[3,4]$.
The first row uses the known mass and $10\operatorname{Re} f_j^*S_X(i)$.
The other entries are new norms and mixed moments. For $J=A$, exchanging
$B,C$ reverses the counts and both degree pairs. This also exchanges the
two norms and preserves the mixed moment.

Write $w_z=\sqrt{10}\,g_j^*f_z$ over the $k$ neighbours of $j$ in $X$.
The common list of length $m$ sums to $v_X$. Its complement sums to
$\sqrt{t_j}-v_X$. Empty lists give zero sums. Each nonempty list of length
$l$ gives the slack
$$
\sum |w_z|^2-\frac{|\sum w_z|^2}{l}
=\frac1l\sum_{z<z'}|w_z-w_{z'}|^2.
$$
Group by the indicated degrees of $j$. Reindex the first term at the edge
$z,j$, with energy $t_z z_{zj}$. Its multiplicity is
$d_A(z)-1_{J=A}$ for the common list and $a-d_A(z)$ for the complement.
Thus the two averages are multiplied by $|X||J|$ and
$a(|J|-1_{J=A})$.

Resolving the projection onto $J$ and then expanding $S_X$ gives
$$
\begin{aligned}
\sum_{i,j\ne i}|v_X|^2+10\,1_{J=A}
&=10\sum_i\|P_J S_X(i)\|^2\\
&=\sum_{z\in X,j\in J} d_A(z)t_z z_{zj}
+10\sum_{z\ne w\in X} m_A(z,w)\operatorname{Re}(f_w^*P_J f_z),
\end{aligned}
$$
where $m_A$ counts common neighbours in $A$. For $J=A$ similarly
$$
\sum_{i,j\ne i}\operatorname{Re}(\overline v_Bv_C)+10
=10\sum_{z\in B,w\in C}m_A(z,w)\operatorname{Re}(f_w^*P_A f_z).
$$
Both diagonal corrections equal $\sum_{i\in A}t_i=10$ since the omitted
$j=i$ gives $v_X=\sqrt{t_i}$. These formulas do not assume average mass
one on the scale $t$.

For the second projection, return to order $A,B,C$ with $i\in A$ and
take $\sqrt{10}$ times the columns
$$
P_C S_B(i),\quad P_C P_B f_i,\quad \sum_{j\in H} f_j .
$$
Here $H$ ranges over classes of $C$ non-neighbours of $i$ by common $B$
count and degree to $B$ capped at four. The last columns are orthogonal,
and their inner products with the first two use the order $A,C,B$. Keep
the exact degree $d$ of $i$ in the Gram. The two entries involving the
second column in the leading square are the existing twice-projected
coordinates. The first diagonal also satisfies
$$
10\|P_C S_B(i)\|^2
=10\sum_{z\in N_B(i)}\operatorname{Re}(S_B(i)^*P_C f_z)
=\sum_{j\in C}|\sqrt{10}\,g_j^*S_B(i)|^2 .
$$
The implementation equates these two sums **for each clipped degree of
$i$**. The first uses $b$ times the edge average and the second uses $c$
times the swapped average with the degree order reversed.

## Covariance over paths between distinct contexts

For $i\in A$ with degrees $(k,l)$ put $t=t_i$ and take $y\sim i$ in
$B$, $w\sim i$ in $C$. Set
$$
q_y=10 f_y^* f_i,\quad r_w=10 f_w^* f_i,\quad
Z_B=\sum_y t_y z_{iy},\quad W_B=\sum_y |q_y|^2=tZ_B
$$
and similarly for $C$. Both $\sum_y q_y$ and $\sum_w r_w$ equal $t$.
For the cap $nt\le h$ from [joint_density.py](joint_density.py), use the
Gram of $1,q_y$ and the slack $(h-nt)t_y z_{iy}$. The root slacks are
$$
kW_B-t^2=\sum_{y<y'}|q_y-q_{y'}|^2,\qquad
h(kZ_B-t)-n(kW_B-t^2)=(h-nt)(kZ_B-t).
$$
The first implies $kZ_B\ge t$ since $t>0$.

For each path $y,i,w$ take the Gram of $1,q_y+r_w,t$. Group the endpoints
by degrees capped at four and common centre count. Average over $B,C$
pairs, summing over their common centres. The first row uses their count,
the two endpoint inner products with the sum of those $f_i$, and their
total $t_i$. The remaining square summed over all paths at fixed $i$ is
$$
\begin{pmatrix}
lW_B+kW_C+2t^2 &(l+k)t^2\\
(l+k)t^2 &klt^2
\end{pmatrix}.
$$
Indeed the cross term is $2\operatorname{Re}((\sum q_y)^*\sum r_w)$.
Consequently $bc$ times the summed endpoint blocks gives exactly $a$
times the root average of this square, in the three corresponding entries.
All three residuals are set to zero.

## Wedges

Use the edge Gram of $1,t_i,t_j,z_{ij}$ and the scalar slacks
$t_i(10-9t_i)$, $t_j(10-9t_j)$ and $z_{ij}(1-z_{ij})$. Triangle freedom
fixes the full edge profile given the two ordered degrees. The sum of
$t_i^2$ over incident $B$ edges is $d_B(i)t_i^2$.

At a centre $i\in A$ group neighbours separately in $B,C$ by their
degrees directed towards $A$ first. The five classes in order are first
component at most two, second component at most two, $(3,3)$, first
component three, and everything else. For each class $H$ put
$Z_H=\sum_{j\in H}z_{ij}$. Use the root Gram of $1,t_i$ and all $Z_H$.
The products $Z_H Z_K$ are nonnegative and sum to the squared or mixed
products of the two context totals in [joint_spectral.py](joint_spectral.py).
The other slacks are
$$
Z_H(1-\sum_K Z_K),\qquad
Z_H^2-\sum_{j\in H}z_{ij}^2=\sum_{j\ne j'\in H}z_{ij}z_{ij'} .
$$
The union of the neighbour sets in $B,C$ is orthonormal by triangle
freedom, giving the first inequality.

For distinct endpoints $y,w$ in these classes, write
$u_i=(g_y^*g_i)(g_i^*g_w)$ on their $m$ common centres in $A$. The
endpoint norm is $|\sum_i u_i|^2$. For fixed ordered endpoint classes
the total of $\sum_i|u_i|^2$ equals the sum over centres of $Z_H Z_K$
with $\sum_{j\in H}z_{ij}^2$ removed when the two classes coincide on
the same side. Thus the root factor is $a$ and the endpoint factor is
$b(b-1)$ or $bc$. Use the sum over $m>0$ of
$$
\sum_i |u_i|^2-\frac1m|\sum_i u_i|^2
=\frac1m\sum_{i<i'}|u_i-u_{i'}|^2.
$$
This is an equality if every contributing pair has only one common
centre, including an empty class of pairs.

### Four-cycle cancellation for two endpoints in a small context

Use only the two signs from line 55 of the
[audited test](../degree30/fastcancel.py). Let $y,w$ be distinct in $B$
with $b\le10$. On their common centres restrict the columns
$\alpha_i=g_i^*g_y,\ \beta_i=g_i^*g_w$, and write $G$ for their
two-column Gram. Then $0\preceq G\preceq I$. For
$D=\sum_i |u_i|^2-|\sum_i u_i|^2$ one has
$$
\det G-2D=\sum_{i<i'}|\alpha_i\beta_{i'}+\alpha_{i'}\beta_i|^2 .
$$
This follows by expanding the two sides with complex conjugates. Put
$x=(\sqrt{p_y},\pm\sqrt{p_w})^\top$ and $L=11-b$. Since each of the
other $b-2$ events has probability at most $1/9$, $9x^*x\ge L$. Hence
$$
9x^*Gx-2LD =
9x^*(G-\det(G)I)x+(9x^*x-L)\det G
+L\sum_{i<i'}|\alpha_i\beta_{i'}+\alpha_{i'}\beta_i|^2\ge0 .
$$
The first term is nonnegative because both eigenvalues of $G$ lie in
$[0,1]$. Sum ten times this inequality over $m\ge2$ in each ordered
class pair. The first term on the left uses the two cell projections
of $f_y,f_w$ in the pair Gram. The sum of $D$ uses the wedge totals
above, since $D=0$ for $m\le1$. For $b=11$ this yields only positivity
of the squared norm. Larger endpoint contexts are omitted as well.

## Size bounds and checks

All new scalar coordinates have modulus at most ten. Swapped moments
use $|v_X|\le\sqrt{10}$ by Bessel. Edge and wedge moments use
$t_i\le10/9$, $|q_y|\le10/9$, $\sum_H Z_H\le1$. For path covariances
the three new entries are stored divided by $2a$. At most $a$ centres
contribute per endpoint pair, and every entry of the square for a single
path has magnitude at most $(20/9)^2$.

Run **python3 -B -S control_swapped.py** in this directory. The
[control](control_swapped.py) assigns each new coordinate directly from
the integer weighted Gram, including the shared density and spectral
coordinates used by these rows. It clears denominators and checks every
new equality, sign and PSD block by integer arithmetic. These controls
supply observed profiles only, bypassing minimality filters.

| Positive realization | Equations | Inequalities | PSD blocks |
|---|---:|---:|---:|
| H33 $(9,12,12)$ | 31 | 39 | 19 |
| Asymmetric split $(10,13,13)$ | 62 | 223 | 103 |
| All sizes distinct $(10,20,21)$ | 144 | 662 | 277 |

Counts precede deduplication. No dimension bound or individual lower
bound on a positive probability enters these families.
