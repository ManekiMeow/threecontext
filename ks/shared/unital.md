# A counterexample to the shared path conjecture

**Theorem.** For all sufficiently large odd prime powers $q$ there is a graph
with four disjoint covers of size $n$, no contacting transversal, and feasible
[shared path matrices](../dimension_paths.md) at $D/r=n$.
The table uses **one** real value for each cyclic word through length four,
across all roots. It satisfies the endpoint tests for every pair of cliques
of every size. All allowed contacts have the same strictly positive second
moment. The only orthogonality cliques of size $n$ are the four covers.

For this graph the [minimum hit score](../shared_paths.md) of **every**
contacting pair equals $1/2$. A [second construction](route_b_lift.md)
gives graphs of cover size $6n$ with contacting transversals, all missing
one full orthogonality clique, with minimum scores at most $2/3$ at every
contacting pair. Both conclusions concern the formal relaxation. Separate [real constructions](../four64/README.md) give actual
four-cover Kochen–Specker sets on both routes.

## The implication being tested

A graph specifies which distinct vertices must be orthogonal. Call every
other pair of distinct vertices a *contact*. Each cover is an orthogonality clique of size $n$.
A colouring is a set of four mutually contacting vertices meeting every
orthogonality clique of size $n$. Fix a contact $x,z$ and put a probability
distribution on the size-$n$ cliques missing both. Its hit score is the
maximum probability of meeting the sampled clique by choosing up to two
mutually compatible common contact neighbours. A pair extends to a colouring
exactly when its minimum score is one. Indeed a distribution positive on
every eligible clique forces a single selection hitting all of them,
including both remaining covers.

For genuine rank-$r$ projections in dimension $D$, normalize the trace by
$r$. At $D/r=n$ the formal test asks for numbers satisfying
$$
 \tau(I)=n,\qquad \tau(P_x)=1,\qquad P_x^2=P_x,\qquad
 P_xP_z=0\ \text{for prescribed orthogonality}.                       \tag{1}
$$
Products here stand for substitutions inside words of length at most four.
Use real traces invariant under cyclic shifts and reversal. Require
absolute value at most one for nonempty words, and nonnegativity for
two-letter words and four-letter words with an opposite vertex repeated.
With $R_C=I-\sum_{y\in C}P_y$ require
$$
 \tau(R_C W)=0\quad (|C|=n,\ \deg W\le3)                            \tag{2}
$$
for every full clique, and for **all** cliques, including incomplete ones,
require
$$
 M_{Q,R}(f)=\tau(Q f R f)\ \ge0,\quad Q,R\in\{I,P_x,R_C\},\quad
 f\in\operatorname{span}_{\mathbb R}\{I,P_y\}.                      \tag{3}
$$
Each endpoint is chosen independently. The associated bilinear matrix
is symmetric by reversal and cyclicity. For genuine projections (3)
measures a squared Hilbert–Schmidt norm divided by $r$. The conjecture
was that (1)–(3) with the stated scalar conditions force a colouring.

**Proof strategy.** A Hermitian unital gives many triangles while
excluding a four-way contact. The four-letter assignment in Section 3
balances positive contributions on cycles with a contact diagonal against
negative contributions on induced squares. Section 4 controls the
eigenvalues at fixed vertex endpoints. Section 5 uses the expansion
bounds in Section 2 to compare the cost of deleting a clique with the
positive contributions retained from a cover. That comparison works
simultaneously for two different incomplete cliques.

Throughout, $O$ and $o$ refer to $q\to\infty$ and are uniform in vertices, choices of subsets and vectors. Bounds for quadratic forms refer to operator norm unless indicated otherwise. Absolute constants may change from line to line. We first choose two small fixed constants $0<\delta\ll\eta\ll1$, then take $q$ sufficiently large. Positivity estimates need only hold eventually.

## 1. The contact graph

The starting point is the Hermitian unital construction of Mattheus
and Verstraëte in *The asymptotics of $r(4,t)$*. We use a family of sign
assignments on each secant to obtain exact balance in the moment tables.
We give the required geometric arguments below. Write $\bar u=u^q$,
$\operatorname{Tr}u=u+\bar u$, and $|u|^2=u\bar u$ in the finite field.
Polarity $\perp$ between projective points refers to the Hermitian form.
It is separate from the prescribed orthogonality of graph vertices.

In the projective plane over $\mathbb F_{q^2}$ use the isotropic points of a nondegenerate Hermitian form in three variables. Write $U$ for this Hermitian unital. It has $q^3+1$ points. Every secant contains $q+1$ unital points, and each point of $U$ is on $q^2$ secants. For instance in coordinates $(u,v,1)$ the unital is $u+\bar u=v\bar v$, plus one point at infinity. Lines through the latter point other than its tangent have $v$ constant. Each nonvertical affine line cuts the equation in a translated norm equation. These descriptions also apply with any prescribed point of $U$ at infinity, by changing Witt basis. Double counting pairs gives $q^2(q^2-q+1)$ secants.

On the $q+1$ points of each secant use $4s$ binary sign assignments forming an orthogonal array of strength four, with each pair of distinct assignments agreeing on a fraction of the coordinates in $[1/4,3/4]$. Such arrays exist. Take $m=\lceil 6\log_2(q+1)\rceil$, choose $q+1$ columns independently uniformly in $\mathbb F_2^m$, and use all $2^m=4s$ linear functionals as sign assignments. The chance of a dependence on at most four columns is $O(q^4 2^{-m})$. For each nontrivial functional, its weight is binomial and a union bound makes all weights lie in the stated interval with probability tending to one. In particular the assignments are distinct. Independence of every set
of at most four columns makes every prescribed pattern on those columns
equally frequent. Thus one fixed sign leaves $2s$ choices, two fixed signs
leave $s$ choices, and after fixing two the other sign coordinates still
have mean zero and are pairwise orthogonal.

A label $a$ is a secant $L_a$ with one of these assignments. In the graph $F$, two labels contact precisely if their secants are distinct, intersect at a point of $U$, and their signs at that point are opposite. We call two underlying secants *disjoint* if they intersect outside $U$. The four-cover graph has vertices $(i,a)$ for $1\le i\le4$. Vertices in distinct covers contact just when their labels contact in $F$. All other distinct pairs are prescribed orthogonal.

Here are two useful facts about secant geometry.

1. For two secants meeting at $P\in U$, a third line joining a unital point of the first secant other than $P$ to a unital point of the second other than $P$ is a *connector*. There are $q^2$ such lines. In the affine coordinates above with $P$ at infinity, the two secants are vertical. A connector meets each in one of $q$ affine unital points. Two connectors using different points on both secants cannot meet at another unital point. Indeed a projection from an affine point $X\in U$ off both verticals relates their $u$-coordinates by $u'-u_X=t(u-u_X)$ where $t=(v'-v_X)/(v-v_X)\notin\{0,1\}$. The trace equations for $u$ and $u'$ give at most one possibility when $t\notin\mathbb F_q$. When $t\in\mathbb F_q$ they would require $t=t^2$ since $v\ne v_X$. This also proves that an affine unital point off the two verticals lies on at most one connector. The connectors split into $q$ classes of $q$ parallel lines. Indeed the affine differences of their endpoint $u$-coordinates have prescribed trace and each difference occurs $q$ times. Parallel lines meet on $P^\perp$, the line at infinity.
2. For two disjoint secants meeting at $P$, choose coordinates so $P=(1,0,0)$ and the two secants span the first and second, respectively first and third, coordinate axes. To obtain these coordinates take the last two basis vectors on the
   two secants in $P^\perp$, and rescale their norms to $-1$ and the norm
   at $P$ to 1. Nondegeneracy gives the restriction on $\gamma$ in the equation
   $$
   |X_0|^2-|X_1|^2-|X_2|^2+\operatorname{Tr}(\gamma\bar X_1X_2)=0,\qquad |\gamma|^2\ne1 .
   $$
   Here $|v|^2=v\bar v$ is the field norm. Their $(q+1)^2$ connectors have equations $X_0=u X_1+v X_2$ with $|u|^2=|v|^2=1$. Partition the connectors by the ratio $w=v/u$, or equivalently their intersection with $P^\perp$. Two connectors $(u,v)$ and $(u',v')$ using different points on both sides meet in $U$ precisely when
   $$
   w'=-\frac{w+\gamma}{1+\bar\gamma w}=:\phi(w).
   $$
   To check this, substitution gives the trace-zero condition on $(1+\gamma/w)(1-u'/u)/(1-v'/v)$. Writing $\alpha=u'/u$ and $\beta=v'/v$, conjugation changes
   $(1-\alpha)/(1-\beta)$ by the factor $\beta/\alpha=w'/w$.
   The trace condition becomes $(w+\gamma)+(1+\bar\gamma w)w'=0$.
   The denominator is nonzero since $|\gamma|^2\ne1$. The map $\phi$ is an involution. A class is fixed precisely when $2+\operatorname{Tr}(\gamma/w)=0$,
   the isotropy condition at $(0,-w,1)$ on $P^\perp$. Thus a connector has $q$ other connectors meeting it at a new unital point in a fixed class, and $q-1$ otherwise. In the latter case each such intersection is at a different point. Indeed two different lines in its opposite class already meet on $P^\perp$ outside $U$.

The first fact rules out four secants with six different unital intersections. Three lines through a single unital point cannot have all signs pairwise opposite. Thus $F$ has no $K_4$.

Write $N_a$ for the neighbors in $F$, $S_{ac}=N_a\cap N_c$, $A$ for the adjacency matrix, and $A_a$ for its restriction to $N_a$. The parameters are
$$
 n=4s q^2(q^2-q+1),\qquad k=|N_a|=2s(q+1)(q^2-1),\qquad
 \lambda=|S_{ac}|=q^2s\quad(a\sim c).                \tag{4}
$$
Here $\lambda$ denotes a common-neighbour count. It will never denote
a hit probability. For contact endpoints the common labels are the $q^2$ connectors with $s$ choices of colors each. They form an independent set. For same-sign endpoints meeting in $U$ add $2s(q^2-2)$ labels through their point of intersection with the opposite sign. For disjoint endpoints there are $(q+1)^2s$ common labels. For labels on the same secant the number is at least $k/4$. Thus every two labels have at least $\lambda$ common neighbors, for $q$ large. We use $k\asymp q\lambda$, $n\asymp qk$ and $k^2/n\sim\lambda$.

In particular the four-cover contact graph is connected, since for any
two vertices there is a common neighbour in a cover different from both.
For a contacting pair the common neighbours in the two remaining covers
are nonempty but cannot supply a contacting pair. The two covers are the
only full cliques still to hit, as proved below. The best single choice
therefore hits the more probable cover, giving minimum score $1/2$.

## 2. Expansion and subsets of neighborhoods

Write $J_T$ for the all-ones matrix on $T$ and $P_T=J_T/|T|$ for the constant projection on a set $T$, and $\operatorname{Var}_T f=\sum_{y\in T}|f(y)-\bar f_T|^2$ for the **unnormalized** variance. All real vectors and projections on subsets below are extended by zero when necessary.

**Spectral estimates.** On the orthogonal complement of constants,
$$
 \|A\|=O(\lambda),\qquad \|A_a\|=O(\lambda/\sqrt q).      \tag{5}
$$
For the first one, decompose the sign assignments on each line into constants, individual coordinate characters and their orthogonal complement. The indicator of opposite signs at a point is $(1-\sigma\tau)/2$. The constant part of $A$ is $2s$ times the secant intersection matrix $B^TB-(q+1)I$, with $B$ the point by secant incidence matrix. Here $BB^T=(q^2-1)I+J$. The character part is a direct sum over unital points of $-2s$ times a complete graph on the $q^2$ secants through that point. All other modes vanish.

For the second estimate, the neighbors of $a$ are on $(q+1)(q^2-1)$ secants, grouped by the point where they meet $L_a$, with $2s$ compatible labels per secant. On the constant part of each secant we get $s$ times the graph of intersection on $U$ away from $L_a$. This graph $H$ has degree $q^2$. Its character part has norm at most $sq$ by the same incidence argument since any unital point off $L_a$ lies on $q+1$ of these secants. For a pair of disjoint secants in $H$, their number of common $H$-neighbors is $q$ or $q-1$ by fact 2 applied to those secants with $L_a$ as a connector. There are only $O(q^2)$ exceptions per row, from secants meeting the given one on $U$. Thus the negative part of $H^2-qJ$ has row sum $O(q^3)$. Its full row sum is also $O(q^3)$, so its absolute row sums are $O(q^3)$. This proves (5).

For $L_a\ne L_c$, let $S^*_{ac}$ be the connector portion of $S_{ac}$, discarding the labels through the common point of the two secants if they meet on $U$. We will use the uniform estimate
$$
 \sum_{c:L_c\ne L_a}\frac{|\sum_{b\in S^*_{ac}} f_b|^2}{|S^*_{ac}|}
     =O(\lambda/\sqrt q)\|f\|^2\qquad(f\perp \mathbf{1}\text{ on }N_a).       \tag{6}
$$
To prove it, first take $f$ of mean zero in each of the $q+1$ groups of $N_a$. The matrix $A^2$ on $N_a$ has entries $|S_{bd}|$. Take the constant $(q+1)^2s$ as baseline. For different secants meeting on $U$, the correction is a linear combination, with coefficients $O(\lambda)$, of the uncolored intersection indicator and that indicator times the sign product at the intersection. For intersections on $L_a$ both indicators give the group matrices, modulo equal-secant blocks which have norm $O(s)$. For intersections off $L_a$ the uncolored matrix is the constant-per-secant part of $2A_a$ and the signed matrix its character part up to sign and the factor two. Estimate (5) bounds their norms on mean-zero vectors by $O(\lambda/\sqrt q)$. Equal-secant blocks in $A^2$ have norm $O(sk)=O(\lambda^2/q)$. Consequently $\sum_c|\sum_{b\in S_{ac}} f_b|^2=O(\lambda^2/\sqrt q)\|f\|^2$. Passing to connectors removes, for a same-sign endpoint $c$, a whole group except one secant. Its sum on $f$ is minus the sum on that secant. The sum of squares of such errors over $c$ is $O(s^2)\|f\|^2$ by Cauchy–Schwarz. This proves (6) on these vectors. For a vector constant in each group with values $g_i$ summing to zero, the connector sums vanish for disjoint $a,c$ and are $-qs g_i$ if $L_c$ meets $L_a$ in group $i$. There are $O(\lambda)$ such $c$ per group. Dividing by the connector size and using
$\|f\|^2=2s(q^2-1)\sum_i g_i^2$ gives $O(s)\|f\|^2$ in (6). This proves (6) in general by splitting $f$ orthogonally.

Two further consequences, for any $D$ such that $m_D(b):=|D\cap N_b|\ge\lambda$ for all $b$, are
$$
\begin{aligned}
 \left\|\sum_c P_{S_{ac}}\right\|_{\mathbf{1}^\perp}&=O(\lambda),\\
 \sum_{c\in D}\operatorname{Var}_{S_{ac}} f
 &\ge c_0\sum_{b\in N_a}m_D(b)|f_b-\bar f_{N_a}|^2
\end{aligned} \tag{7}
$$
for an absolute $c_0>0$. The norm in the first line denotes compression to the mean-zero space on $N_a$. Center $f$ on $N_a$. Same-line $c$ contribute at most $4s\|f\|^2$ to the sum of squared mean projections. The connector contributions are $o(\lambda)\|f\|^2$ by (6). For same-sign $c$ the additional part $T=S_{ac}\setminus S^*_{ac}$ satisfies $|T|/|S_{ac}|\le2/3$. Its squared sum divided by $|S_{ac}|$ is at most $(2/3)\sum_{b\in T}|f_b|^2$. In the first line each $b$ belongs to only $O(\lambda)$ such additional parts. In the second line retain the bound $(2/3)\sum_b m_D(b)|f_b|^2$ for their sum, using $(u+v)^2\le(5/4)u^2+5v^2$ to add the connector term. Subtract from the corresponding total sum of squares. This proves (7).

**Anchor sets.** An anchor set $D$ is the whole label set, or $N(K)=\bigcup_{z\in K}N_z$ for a nonempty collection of labels $K$. Write $t_D=q$ in the first case and otherwise the smaller of $q$ and the number of distinct secants supporting $K$. Then
$$
 m_D(b)\ge c_1t_D\lambda,\qquad |D|\ge c_2 t_D k.                 \tag{8}
$$
Indeed, if a generating label uses $L_b$, we have at least $k/4$ neighbors in common. Otherwise take $t_D$ distinct generating secants. The connector sets relative to $b$ each have at least $\lambda$ elements, and any two overlap in $O(qs)$ elements. To see the latter, project one generating secant onto the other from each unital point $X$ on $L_b$ off both. If the generating lines meet on $U$, fact 1 gives at most two common points including their intersection. In the disjoint case use coordinates in fact 2. The projection condition is $X_0=uX_1+vX_2$, a norm-one circle intersection in $u$ with at most two solutions unless $X_0=0$ and $|X_1|^2=|X_2|^2$. This follows also by multiplying the norm equation for $v$ by $u$. If $L_b$ is contained in $X_0=0$, the Hermitian equation there permits at most two such points since $q$ is odd. Otherwise there is at most one. These exceptional points contribute $O(q)$ secants in total. Cauchy–Schwarz on the union of the $t_D$ connector sets now gives (8), and summing $m_D$ gives the size estimate.

For $b$ fixed and $a\in N_b$, the degree of $a$ into $D\cap N_b$ is at most
$$
 C\,m_D(b)/q                                                       \tag{9}
$$
except for $O(t_D s)$ labels $a$. It is always at most $\lambda$. Indeed (9) is immediate if $t_D=q$ or a generator uses $L_b$. Otherwise, for each generating secant different from $L_a$, count the lines meeting $L_a,L_b$ and that secant on $U$. The lines meeting the first two away from their common point are connectors. By fact 1 each unital point of the third line away from the first two belongs to at most one connector. Each possible intersection of the third line with the first two adds at most $q$ connectors. The common point of the first two cannot be used by a contact neighbor of both. Thus there are $O(qs)$ labels per generating secant and the exceptional $a$ use only those generating secants.

In particular for anchor sets $D,E$, counting ordered contact pairs between the indicated subsets gives
$$
 e(D\cap N_b,E\cap N_b)\le C\,m_D(b)m_E(b)/q.                      \tag{10}
$$
The exceptional term in (9) is at most $O(t_D s\lambda)$, absorbed using (8).

For a clique of prescribed orthogonality, regard its four parts as label sets with no contacts between parts. At most one part can occupy a substantial fraction of any label neighborhood. More precisely choose $\rho=q^{-1/8}$. If one part contains at least $\rho k$ labels from some $N_b$, then the union of the other three parts has size $o(k)$, counting multiplicity. Indeed put $f=\mathbf{1}_X-|X|/k$ on $N_b$ for that part's intersection $X$ with the neighborhood. For every other part's label $z$ on a different secant from $b$, the connector set $S^*_{bz}$ avoids $X$. Its contribution to (6) is at least $\rho^2\lambda$. There are only $4s$ labels on $L_b$. Equation (6) bounds the number on different secants in each other
part by $O(k/(\rho^2\sqrt q))=O(k q^{-1/4})$.
Call a part satisfying this threshold for some $N_b$ large.

We can assume the clique is maximal. Use the large part as anchor cover $j$, let $K$ consist of all remaining vertices of the clique and $D$ the complement of the large part inside that cover. Then $D=N(K)$ by maximality. If $K$ is empty the clique is the entire cover, whose remainder is zero. When there is no large part, take $D$ a whole cover and $K$ the whole clique. In either nontrivial case the clique remainder is formally $\sum_{a\in D}P_{j,a}-\sum_{z\in K}P_z$ under the cover identities, and $m_K(b)=o(k)$ uniformly, counting multiplicities. Equations (8)–(9) give
$$
 \begin{aligned}
 m_K(b)&=o(m_D(b)),\\
 e(K\cap N_b,E\cap N_b)&=o(m_D(b)m_E(b)/q) .
\end{aligned} \tag{11}
$$
For $t_D<q$, use $m_K\le 16s t_D=O(m_D/q^2)$
and bound the edge count by $\lambda m_K(b)$. For $t_D=q$, apply (9) for $E$ and use $m_K=o(k)$ and the negligible exceptional term $O(t_Es\lambda)$.

Also
$$
 |K\cap E|=o(t_E k) .                                              \tag{12}
$$
For $t_E=q$ use $|K|=o(n)$ by summing $m_K$. Otherwise $E$ is contained in the union of the neighborhoods of $t_E$ underlying secants, allowing all their colorings. Each such neighborhood contains $o(k)$ elements of $K$ since averaging $m_K$ over the colorings counts each such element with probability one half. This argument also gives $|E|\le 2t_E k$ for any anchor, enlarging the constant to an absolute constant when $E$ is full.

**Full cliques.** A clique without a large part has size $o(n)$ by
summing $m_K$ over all labels. A maximal clique with a large part and
nonempty $K$ has size $n-|D|+|K|<n$, since $|D|\ge k$ and $|K|=o(k)$.
Consequently the four covers are the only orthogonality cliques of
size $n$ and none is larger.

**Two variance estimates.** For $f$ on all labels with global mean zero,
$$
 \sum_{a\in D,c\in E,\ a\ne c}\operatorname{Var}_{S_{ac}} f
 \ge c_3\sum_b m_D(b)m_E(b) f_b^2 .                                \tag{13}
$$
Apply (7) first for fixed $a$, then sum over $a\in D$. The equal-label term costs at most $\|f\|_{N_a}^2$ per $a$, which is harmless compared with the final bound since $m_E\ge\lambda$. In replacing $(f_b-\bar f_{N_a})^2$ by $f_b^2/2-\bar f_{N_a}^2$, the total error is bounded by
$$
 \max_a\sum_{b\in N_a}m_E(b)\cdot\|Af/k\|^2
   \le C\lambda |E|\,(\lambda/k)^2\|f\|^2
   =o(t_D t_E \lambda^2)\|f\|^2 .
$$
Here $\sum_{c\in E}|S_{ac}|=O(\lambda |E|)$ by the intersection counts, including $O(sk)$ for same-secant labels, and we used (5) and $|E|=O(t_E k)$.

For functions $u$ on $D$ and $w$ on $E$, after a shift $u\gets u-h,w\gets w+h$ by some real $h$,
$$
 \sum_{a\in D,c\in E,\ a\sim c}(u_a+w_c)^2
 \ge c_4\left(\sum_{a\in D}m_E(a)u_a^2+\sum_{c\in E}m_D(c)w_c^2\right).      \tag{14}
$$
If $t_D t_E$ exceeds a sufficiently large absolute constant, center $u$ on $D$ and extend both by zero for this estimate. The cross term is bounded using (5) by $O(\lambda)\|u\|\|w\|$ and (8) absorbs it. Otherwise $D$ is a union of neighborhoods on boundedly many underlying secants. Denote the left side by $L$. For any generating label $z$, restrictions to $N_z$ satisfy
$$
 L\ge \sum_{c\in E}\operatorname{Var}_{S_{zc}} u
 \ge c_0\sum_{a\in N_z}m_E(a)|u_a-h_z|^2,\qquad h_z=\bar u_{N_z}.
$$
Hence $\sum_{c\in E}m_{N_z}(c)|w_c+h_z|^2=O(L)$. Since $m_{N_z}(c)\ge\lambda$, all $h_z$ differ by at most $O(\sqrt{L/(\lambda |E|)})$. Choose one generating label per generating secant. The sum of their $m_{N_z}$ dominates $m_D$ up to an absolute factor, by the common-neighborhood formulas applied to each whole generating secant, including when $L_c=L_z$. Each selected $m_{N_z}$ sums over $E$ to $O(\lambda |E|)$. We can therefore replace the finitely many $h_z$ by one of them to conclude $\sum_{c\in E}m_D(c)|w_c+h|^2=O(L)$. The estimate on $u$ follows by the triangle inequality on edges.

## 3. Formal moments

Assign the empty word $n$, singletons 1, contacting pairs $p=1/k$, and contact triangles $t=p/\lambda$. Impose cyclicity, reversal, collapse of consecutive repeats of the same vertex and zero on consecutive orthogonal vertices (including across the cyclic boundary). Define
$$
 v=\frac{t}{(q-1)^2s},\qquad g=p/k,\qquad
 \xi=(1-\eta-\delta)g .
$$
Here $t$ is a triangle moment. Note $qsv\sim2g$ and $t\sim 2qg$.
A vertex letter includes its cover index. Two distinct vertices with the
same underlying label are orthogonal. We now use $U$ for an array of
numbers, since the unital will occur only in geometric descriptions.

Consider a four-cycle of labels $a,b,c,d$ with consecutive contacts and adjacent covers different. The table for the cycle depends only on whether opposite covers agree. A matrix $Z^{ac}$ on $S_{ac}$ specifies entries $Z^{ac}_{bd}$. Entries on inadmissible label cycles are understood to be zero. Put $(\Gamma Z)^{ac}_{bd}=Z^{bd}_{ac}$. The assignments are

| Opposite cover coincidences | Table |
| --- | --- |
| Neither | $V$ |
| Only the covers of $b,d$ agree | $U$ |
| Only the covers of $a,c$ agree | $R=\Gamma U$ |
| Both | $W=U+R-V$ |

All these arrays are symmetric in each opposite pair and $V,W$ are invariant under $\Gamma$.

**The array $V$.** Here the two pairs are the opposite pairs of
secants and, when both pairs are disjoint, $P=L_a\cap L_c$ and
$Q=L_b\cap L_d$. Set
$$
 V^{ac}_{bd}=
 \begin{cases}
 v & a\sim c\ \text{and }L_b,L_d\text{ disjoint, or vice versa},\\
 -v/[2(q-1)] & \text{both pairs disjoint and }P\not\perp Q,\\
 0&\text{otherwise}.
 \end{cases}
$$
For $a\sim c$ this has row sum $t$ and on the centered space of $S_{ac}$ norm $O(t/q)$. It is $v$ times the tensor product of two loopless complete graphs of size $q$ and an all-ones matrix of size $s$, by fact 1. For disjoint endpoints, each connector sees $r=q$ or $q-1$ connector lines meeting at a new unital point (fact 2), with half the $s$ compatible labels in contact there. Among the $q^2-r$ remaining lines using different points on both sides, $q$ are in the same ratio class when $r=q-1$, and none when $r=q$. The number of negative lines is therefore $r(q-1)$. This gives row sum zero. Every other endpoint type has zero matrix.

**The array $U$.** On disjoint $a,c$ define $Y^{ac}$ as follows. In $S_{ac}$ put $K_{bd}=1$ for equal ratio classes, zero otherwise. On each fixed ratio class, the simultaneous intersection point is $Q\in U$. Add to this block the outer product of the signs at $Q$ (so entries become 0 or 2). Let $Y^{ac}=4v(K-J/(q+1))$, then replace each diagonal secant block (the $s$ labels of a single connector) by $4vs(1-1/(q+1))I$. This keeps the row sums zero since within one connector the signs at
the third point $Q$ sum to zero after fixing its endpoint signs. Set $Y=0$ on all other pairs.

For distinct labels $a,c$ put
$$
 U^{ac}=\begin{cases}
 \eta t I+(1-\eta)V^{ac}& a\sim c,\\
 \xi(I-P_{S_{ac}})+Y^{ac}&a\not\sim c.
 \end{cases}
 \qquad
 U^{aa}=pI_{N_a}-\sum_{c\ne a}U^{ac}.                               \tag{15}
$$
The row sums of $U^{ac}$ equal those of $V^{ac}$, including $a=c$ since a neighbor of $a$ has $\lambda$ neighbors within $N_a$. For $b\in S_{ac}$, interchanging opposite pairs and using (15) with
first label $b$ gives
$$
 \sum_d R^{ac}_{bd}=\sum_d U^{bd}_{ac}=p\,\mathbf{1}_{a=c}.
$$ The same holds for $W^{ac}$. Thus summing over any one basis label in a four-letter trace leaves the required three-letter trace. If the inserted cover contains one of the adjacent endpoints, only its own label can survive, already handled by cyclic reduction. The analogous assertions for shorter words follow from $k,\lambda$. This proves all four cover identities through degree four.

## 4. Fixed-vertex path blocks

For clarity, $I_T$ denotes the coordinate identity on $T$ extended by
zero, while $P_T$ is the constant projection from Section 2. Here and below letters denoting sums of labels as endpoints mean the corresponding sums of formal path matrices. Write $M_{x,z}(f)$ for the quadratic form on a middle combination $f$ using projectors at the two indicated vertices. For $x=(i,a)$, $z=(j,c)$, the middle labels away from endpoint covers in each remaining cover $\ell$ are restricted to $S=S_{ac}$. The middle functions there are denoted $f_\ell$. When $x=z$ there are three remaining covers and $S=N_a$.

By (2) for the four covers, the identity column is a sum of the
middle columns in any remaining cover. In the endpoint covers, a
middle vertex either gives a zero column or duplicates the identity
column by reduction. The target estimates are as follows. For different endpoint covers, a contacting pair gives the term
$$
 p\left| f_x+f_z+\sum_{\ell\ne i,j}\bar f_{\ell,S}\right|^2.         \tag{16}
$$
For $x=z$ one gets
$$
 \left| f_x+\sum_{\ell\ne i}\bar f_{\ell,N_a}\right|^2.             \tag{17}
$$
Otherwise there is no such term. In each case add a quadratic form on the centered functions in the remaining covers. The bounds below are factors multiplying $\sum_\ell\operatorname{Var}_S f_\ell$. Constants $c,C>0$ are absolute for sufficiently small $\eta,\delta$ and sufficiently large $q$ depending on them.

| Labels | Lower | Upper |
| --- | --- | --- |
| $a\sim c$ (also for equal covers) | $c\eta t$ | $C\eta t$ |
| $a\ne c$, noncontact, different secants | $cg$ | $Cg$ |
| $a\ne c$, same secant | $cg$ | $Ct$ |
| $a=c$ (including $x=z$) | $0$ | $C\delta p$ |

The direct terms (16) and (17) follow from the row sums. On the centered spaces the block on two remaining covers has diagonal $U$, off-diagonal $V$, so its spectral tests are $U\pm V$. The block on three remaining covers has diagonal $W$ and off-diagonal $R$, so the tests are $U-V$ and $U-V+3R$. We prove the estimates by computing these matrices.

**Different labels.** For $a\ne c$, $R^{ac}$ is determined by its off-diagonal entries and row sum zero. It has three contributions from (15).

* Contact $b,d$ contribute $(1-\eta)V^{ac}_{bd}$ on those pairs, only for disjoint $a,c$. Center that contribution by setting the diagonal to minus the row sum.
* Noncontact distinct $b,d$ give off-diagonal $-\xi/|S_{bd}|$, a positive semidefinite weighted Laplacian after setting its diagonal. Its norm is $O(\xi |S_{ac}|/\lambda)$, at most $O(t)$ and at most $O(g)$ for different secants.
* The remaining term has the off-diagonal of $\Gamma Y$ and its diagonal set to give row sum zero. Denote this completed matrix by $Z^{ac}$.

Here is the polarity rule for the last term. Take two different
endpoint secants meeting at $P$ and two disjoint opposite secants
meeting at $Q$. The positive part of $(\Gamma Y)^{ac}_{bd}$ occurs
only if $P\perp Q$, since this is precisely the equal-ratio condition
in the opposite description. Its coefficient in units of $4v$ is
$1+\sigma_a(P)\sigma_c(P)$ if $P$ is isotropic and 1 otherwise,
where $\sigma_a$ denotes the assignment on $L_a$.

For $a,c$ on the same secant $Z^{ac}=0$ by the diagonal secant replacement. For a contact it has norm $O(qsv)=O(g)$, since the nonzero positive ratio term would require the opposite intersection to lie on the tangent at $L_a\cap L_c$, and the added signs there cancel it. This already proves the contact and equal-secant estimates since $\|V^{ac}\|_{\mathbf{1}^\perp}=O(t/q)$ for contacts.

For same-sign $a,c$ intersecting at a unital point $P$, split $S_{ac}$ into the $q^2s$ connector labels $G$ and the $2(q^2-2)s$ labels $H$ through $P$. Within $G$ partition by parallel classes of size $qs$ (fact 1) and write $\Pi$ for the projection onto functions constant on these classes. The leading expression for $Z^{ac}/(4qsv)$, up to $O(1/q)$ in norm, is
$$
 \begin{pmatrix}
 I+2\Pi-P_G &-\sqrt 2\,e_G e_H^T\\
 -\sqrt 2\,e_H e_G^T&I
 \end{pmatrix},                                                   \tag{18}
$$
where $e_T$ is a unit constant vector. Indeed the positive off-diagonal term comes only from parallel connectors intersecting on $P^\perp$ and is doubled by the common sign. A line through $P$ in $H$ meets the tangent only at $P$, which
lies on no connector, so this positive term never occurs in $G\times H$.
In $G\times G$ and $G\times H$ the negative term $-4v/(q+1)$ fills all but $O(qs)$ entries in each row or column. For $G\times H$ this count follows from fact 1, by counting unital points on the opposite secant. There is no $H\times H$ term. For the diagonal correction, before centering each row sum in units
of $4qsv$ is $-1+O(1/q)$. On a $G$ row the leading terms are
$2-1-2$ and on an $H$ row the leading term is $-1$. This gives (18). On the two constants the displayed matrix has entries $2,-\sqrt2,1$ and is positive semidefinite. On the remaining spaces it is positive definite. This proves the desired estimates here.

It remains to consider disjoint $a,c$. Put $P=P_S$. Let $\Pi$ project onto the constants of each ratio class, and $\Psi$ onto the sign vector at the common unital point of each fixed class, summed over these classes. Thus $K/((q+1)s)=\Pi+\Psi$. Put $L=\Pi+\Psi-P$. This is an orthogonal projection. For $B$ the adjacency of $F$ restricted to $S$, write $H_0$ for the operator interchanging unit class constants by $\phi$ and acting as $-I$ on the range of $\Psi$, zero elsewhere. We have
$$
 B=\tfrac12(q+1)s\,H_0+O(s),\qquad
 V^{ac}=g(H_0-P)+o(g),\qquad Y^{ac}=8gL+o(g).                     \tag{19}
$$
For the first identity split each connector's $s$ labels into the constant vector and signs at the other unital points. These are mutually orthogonal under the two prescribed signs, by strength four. In a nonfixed ratio class the matching opposite class is complete apart from two forbidden lines per row. The individual crossing signs occur in disjoint pairs, with norm $s/2$ on each pair. A fixed class gives the complete constant and negative sign blocks except for pairs on identical lines. This proves the $O(s)$ bound. The negative term of $V^{ac}$ has only $O(qs)$ missing entries per row from a full constant matrix, proving the second identity. The diagonal secant correction to $Y$ costs $O(sv)$ in norm.

For $Z^{ac}$ the positive term of $\Gamma Y$ survives just on nonfixed equal ratio classes, since the opposite intersection must be nonisotropic. Its negative term misses $O(qs)$ entries per row. Hence
$$
 Z^{ac}=8g(\Pi_{\mathrm{nf}}-P+I_{\mathrm{fix}})+o(g)\succeq 8gL-o(g)I .     \tag{20}
$$
Here $\Pi_{\mathrm{nf}}$ is the projection onto nonfixed class constants and $I_{\mathrm{fix}}$ the identity on the fixed classes. The diagonal comes from the zero row sums. On nonfixed classes the
two leading row sums cancel, and on fixed classes the negative term
alone needs compensation. The inequality uses
$I_{\mathrm{fix}}\succeq(\Pi-\Pi_{\mathrm{nf}})+\Psi$ since the indicated
constants and signs are orthogonal. The Laplacian contribution of noncontacts is $\xi(I-P)+o(g)$, because outside $O(qs)$ exceptional entries per row the opposite pair is disjoint and $|S_{bd}|=(q+1)^2s$. The contact term is $(1-\eta)g(H_0-I)+o(g)$ including its diagonal.

Consequently $U\pm V$ on the centered space are bounded below by $\xi-o(g)$ since $H_0-P$ is a contraction supported on $L$. On the same space $U-V+3R$ is bounded below, up to $o(g)$, by
$$
 (4\xi-3(1-\eta)g)I+32g L+(2-3\eta)g(H_0-P).
$$
The coefficient of $I$ is $(1-\eta-4\delta)g>0$. All upper bounds are $O(g)$. This finishes the different-label cases.

**Equal labels.** We first check
$$
 \left\|\sum_{c\ne a} Y^{ac}\right\|=o(p).                        \tag{21}
$$
The diagonal is $O(ksv)=o(p)$. For different $b,d\in N_a$, the corresponding entry in the sum is $-Z^{bd}_{aa}$ by the zero-row-sum definition of $Z$. There are $O(\lambda)$ choices of $d$ per $b$ using identical or intersecting secants, with $Z$ of norm $O(g)$. For disjoint $b,d$ use (20). The indicated diagonal is $o(g)$ unless the connector $a$ is in a fixed class, in which case it is $O(g)$. Given $a,b$, this last exception occurs for only $O(\lambda)$ choices of $d$. Indeed $L_b\cap L_d$ must lie on a tangent at one of the $q+1$ unital points of $L_a$. Each tangent meets $L_b$ in one point, and the disjoint intersections are off $U$. Such a point lies on at most $q+1$ possible secants $L_d$ meeting $L_a$ on $U$. Thus the absolute row sums in (21) are $o(p)$.

The sum of $V^{ac}$ over $c\sim a$ equals $(t/\lambda)A_a^2+O(p/q)$ by the contact estimate for $V$. Indeed
$\sum_{c\sim a}P_{S_{ac}}=A_a^2/\lambda$ and
$\sum_{c\sim a} I_{S_{ac}}=\lambda I_{N_a}$, so the centered errors
sum to at most $O(\lambda t/q)=O(p/q)$ in norm. Its norm on the centered space of $N_a$ is $o(p)$ by (5). In the sum of $\xi(I-P_{S_{ac}})$ in (15) the identity terms give $\xi(k-\lambda-1)I$, and the constant projections have centered compression $O(\xi\lambda)$ by (7). It follows that
$$
 U^{aa}=\delta p I+o(p)\quad\text{on the centered space}.
$$
For $R^{aa}$ its diagonal entries are $U^{bb}_{aa}=\delta p+o(p)$. Off the diagonal the contact entries are $\eta t$, and distinct noncontacts give $\xi+O(\xi/\lambda+vs)$ by (15). Thus on the centered space $R^{aa}=\delta p I+o(p)$ by (5). Since $V^{aa}=0$, all the equal-label assertions follow. This proves positivity and the stated estimates for all fixed-vertex path blocks.

## 5. All clique constraints

We now verify that every clique remainder can be used as either or both endpoints. This is stronger than just testing full covers. The identities permit addition of constants to each covering middle function with total shift zero. We absorb a middle identity coefficient into one whole cover. All quadratic forms below are on these middle functions. Write $M_{X,Y}=\sum_{x\in X,z\in Y} M_{x,z}$ for endpoints which are sums. In particular any full cover may represent the identity.

We use repeatedly the following compression observation. For a clique with anchor $D$ in cover $j$ and remaining vertices $K$, let $R_C=D-K$ in endpoint notation. For any endpoint $Y$, $M_{R_C,Y}$ has zero rows and columns on vertices of $C$. This follows by consecutive orthogonality and cancellation. The same holds for the second clique in $M_{R_C,R_F}$. Thus one can first orthogonally project away the span of those labels using the positive semidefinite form $M_{D,Y}$ when $Y$ is a vertex or an anchor set, or $M_{D,E}$ in the two-clique case. This remains valid for a singular form, by ordinary finite-dimensional projection in its quotient by the nullspace. On a vector $f$ so chosen,
$$
 M_{K,Y}(f)\le M_{K,Y}(f+\psi) \qquad
       (\psi\text{ supported on }K).                               \tag{22}
$$
Indeed $M_{K,Y}$ is positive semidefinite by Section 4, and its rows on $K$ agree with $M_{D,Y}$. In the two-clique case this applies separately to $K$ and to the second clique's analogous set. In particular, upper bounds may set a direct endpoint coefficient on $K$ to zero.
This substitution is made only on the right of (22), after selecting
the shared representative for the comparison. For the summand with endpoint $z\in K$, all other vertices of $K$
give zero middle rows by consecutive orthogonality. The coefficient at
$z$ itself occurs only in a direct term of type (16) or (17). Therefore
the centered functions and additional means in each summand may be
evaluated on the original representative when all direct coefficients
on $K$ are set to zero. All middle expressions differing by a zero-total shift of cover constants have the same quadratic and bilinear forms.

### One clique and a vertex

Fix $x=(i,a)$. It suffices to prove $M_{x,K}\le\tfrac12 M_{x,D}$ on representatives as in (22). The following gauges and estimates are convenient.

We use $f_x$ for the coefficient at the vertex $x$, and write
$f_\ell$ for the whole coefficient function in cover $\ell$.
If $i\ne j$, set $f_x=0$, center the middle functions on $N_a$ in each cover other than $i,j$, and allow the remaining constant in cover $j$. Within that cover only $f_j$ on $D\cap N_a$ matters for $M_{x,D}$. Values on the omitted part of cover $j$ affect neither $M_{x,D}$ nor $M_{x,K}$, so take them zero. Then $M_{x,D}$ bounds below, up to an absolute positive factor,
$$
 p\|f_j\|^2_{D\cap N_a}
   +g\sum_{\ell\ne i,j}\sum_{b\in N_a}m_D(b) f_\ell(b)^2 .         \tag{23}
$$
For the second summand use the centered bounds of Section 4 and (7), omitting the single equal-label endpoint, which costs only $g\sum\|f_\ell\|^2$. For the first summand use (16). The additional means there contribute at most $O(p/q)\sum\|f_\ell\|^2$ by (5), since on contacting endpoints they are the entries of $A_a f_\ell/\lambda$. This is bounded by the second summand. As usual if a positive quadratic form controls $B$ and controls $A-CB$ for nonnegative $A,B$, it controls $A+B$ up to an absolute positive factor.

If $i=j$, center all other middle covers on $N_a$. We obtain instead a lower bound by a constant times
$$
 \mathbf{1}_{a\in D}|f_x|^2+
 g\sum_{\ell\ne i}\sum_{b\in N_a}m_D(b)f_\ell(b)^2,                \tag{24}
$$
using (17). In both cases, when $D\supseteq N_a$ the lower bound on each centered function improves to $c\eta p\|f_\ell\|^2$. Sum the contact variance over $c\in N_a$ and use $\lambda I-A_a^2/\lambda$ and (5).

For the upper bound on $M_{x,K}$ set the direct coefficient of each $z\in K$ to zero using (22). If $x\in K$, instead minimize (17) by changing $f_x$. That change affects no other term in $M_{x,K}$. For a label $c$ of $z$ different from $a$, noncontact centered contributions are bounded above by a constant times
$$
 g\sum_{\ell\ne i}\sum_{b\in N_a}m_K(b) f_\ell(b)^2
    + t s\sum_{\ell\ne i}\|f_\ell\|^2 ,
$$
since $O(s)$ choices use $L_a$. This is $o(1)$ times (23) or (24) by (11) and $ts=o(g\lambda)$. Contact centered contributions, and the squares of the additional means in (16), are bounded by a constant times
$$
 t\sum_{\ell\ne i}\sum_{b\in N_a}|K\cap N_a\cap N_b| f_\ell(b)^2 .
$$
For $t_D<q$ this is negligible by $m_K=O(m_D/q^2)$. For $t_D=q$, the centered contributions carry the extra factor $\eta$, and $|K\cap N_a\cap N_b|\le 4\lambda$. These terms are at most $O(\eta)$ times the lower bound. For the means use (5) on the centered functions to obtain $O(p/q)\sum\|f_\ell\|^2$ with at most four copies. The possibly uncentered $f_j$ also contributes $O(pm_K(a)/k)\|f_j\|^2=o(p)\|f_j\|^2$. This handles all direct terms, since a root coefficient $f_x$ in (16) was set to zero when $i\ne j$, and when $i=j$ with $a\notin D$ no such contact with $K$ exists. When $i=j$ and $a\in D$ the direct root part costs $O(pm_K(a))|f_x|^2=o(1)|f_x|^2$.

Finally if the label $a$ itself occurs in $K$, then $D\supseteq N_a$. After minimizing (17) if needed the equal-label vertices contribute at most $C\delta p\sum_{\ell\ne i}\|f_\ell\|^2$. This costs $O(\delta/\eta)$ of the improved lower bound. We have therefore proved the desired comparison by choosing $\eta$ sufficiently small, $\delta/\eta$ sufficiently small and $q$ sufficiently large.

### Two cliques

Write $R_C=D-K$ and $R_F=E-L$ with anchor covers $j,h$ respectively. Work on representatives orthogonal to the span of $C\cup F$ in $M_{D,E}$. We will bound $M_{K,E}$ and $M_{D,L}$ separately by less than half of $M_{D,E}$. The term $M_{K,L}$ is positive semidefinite.

If $j\ne h$, center every middle function outside $j,h$ on the whole label set. In covers $j,h$ only the functions on $D,E$ respectively matter. The omitted labels can be set to zero, since an omitted label is orthogonal to all its own anchor and the remaining vertices of its own clique. The remaining zero-total shift between the two anchor covers is chosen as in (14). Define
$$
 H(f)=\sum_{\ell\ne j,h}\sum_b \frac{m_D(b)m_E(b)}{k^2} f_\ell(b)^2
     +\sum_{a\in D}\frac{m_E(a)}{k} f_j(a)^2
     +\sum_{c\in E}\frac{m_D(c)}{k} f_h(c)^2 .                     \tag{25}
$$
Then $M_{D,E}\ge c H$ for an absolute $c>0$. Indeed the first part follows from (13) and Section 4. In (16) the additional means contribute at most a constant times the first part by Cauchy–Schwarz and (10), as follows
$$
 p\sum_{a\in D,c\in E,\ a\sim c}|\bar f_{\ell,S_{ac}}|^2
  \le t\sum_b e(D\cap N_b,E\cap N_b) f_\ell(b)^2 .
$$
Use (14) for the other two parts.

If $j=h$, center the other three functions on all labels and retain $f_j$ only on $D\cap E$. Replace the last two sums in (25) by $\sum_{a\in D\cap E}|f_j(a)|^2$. Again $M_{D,E}\ge cH$, since (13) handles the three other functions, and in (17) their extra means cost at most $O((\lambda/k)^2)\sum\|f_\ell\|^2$ by (5). This is bounded by the first part since $m_D,m_E\ge\lambda$.

Now use (22) to bound $M_{K,E}$ after zeroing its endpoint coefficients in $K$. Throughout, for **every** cover the weights $m_D m_E/k^2$ are bounded by the corresponding weights in $H$ on its retained support.

* For distinct underlying labels with different secants and no contact, the cost is bounded by $C g\sum_{\ell,b} m_K(b)m_E(b) f_\ell(b)^2=o(H)$ by (11). The extra allowance for a common secant costs at most $Cts\sum_{\ell,b}m_E(b) f_\ell(b)^2=o(H)$ since $ts=o(g\lambda)$.
* For contact labels, the centered terms and additional means cost at most $Ct\sum_{\ell,b}e(K\cap N_b,E\cap N_b)f_\ell(b)^2=o(H)$ by (11). The direct endpoint in $E$ contributes at most $Cp\sum_{c\in E}m_K(c)f_h(c)^2=o(H)$, also by (11).
* Equal-label centered terms cost at most $C\delta p\sum_{\ell,b}m_{K\cap E}(b) f_\ell(b)^2$, counting label multiplicity. For $t_D<q$ use $m_K=O(m_D/q^2)$ and $m_E\ge\lambda$. For $t_D=q$ use $m_D\ge c_1 q\lambda\asymp k$ and $m_{K\cap E}\le4m_E$. The cost is at most $O(\delta)H$.
* For a repeated vertex, the direct term (17) after zeroing the coefficient costs only a constant times
  $$
  \sum_{\ell\ne h}\sum_{a\in K\cap E}|\bar f_{\ell,N_a}|^2 .
  $$
  If $t_D<q$, Jensen’s inequality and $m_K=O(m_D/q^2)$ make this $o(H)$ as above. If $t_D=q$, any globally centered function here gives a bound $O((\lambda/k)^2)\|f_\ell\|^2=o(H)$ by (5) since $m_D\asymp k$. The only possibly uncentered function occurs when $j\ne h$ and $\ell=j$. Center it just for this estimate, extending the retained function by zero. The constant part contributes at most $|K\cap E|\|f_j\|^2/n=o(t_E/q)\|f_j\|^2$ by (12), also $o(H)$ by (8).

This proves $M_{K,E}\le (O(\delta)+o(1))H$. The same proof with anchors interchanged bounds $M_{D,L}$, using exactly the same representatives and lower bound (25). The lower-bound constant is absolute. Decreasing $\delta$ if necessary and taking $q$ large gives the two-clique result.

### Completion of the verification

For a nonmaximal clique extend it to any maximal one. Its remainder is the sum of that maximal remainder and the omitted vertex projections. The cases above and Section 4 prove all pairs of endpoints by addition. Identity endpoints are obtained by summing a cover. The trace of every clique remainder is therefore nonnegative. For any clique of size $n$ it is zero, so the positive semidefinite block with the remainder and the identity has zero identity row. Consecutive repetitions identify its singleton diagonal entries with that row. Thus its entire block vanishes. Summing over any cover in the other endpoint shows each block with that remainder and a vertex is zero as well. This gives every full basis identity through degree four.

The required repeated-opposite and two-letter nonnegative moments are diagonal entries of the fixed-vertex blocks or follow directly from the definition. Individual four-letter magnitudes are at most one by the same blocks and Cauchy–Schwarz, since each diagonal is bounded by the diagonal after summing one endpoint over its cover. This proves (1)–(3) and the remaining conditions of the theorem.

## 6. What this construction leaves open

The table itself cannot come from rank-one projectors. For a contact
$x=(i,a)$, $y=(j,b)$, the equal-label estimates of Section 4 and the
zero constant modes give
$$
 \tau(P_xP_yP_xP_y)=W^{aa}_{bb}
       =2\delta p+o(p),\qquad \tau(P_xP_y)^2=p^2=o(p).
$$
For rays these two quantities must agree. More generally, rays require
$\tau(P_xP_yP_xP_z)=\tau(P_xP_y)\tau(P_xP_z)$, and each real path
matrix for two vertex endpoints has rank at most two because all
$P_x f P_z$ lie in a single complex line. Neither condition was included
in the conjecture.

There is a large rank discrepancy even after fixing two distinct endpoints.
For each contacting pair $x,z$ in the unital table the real path matrix has
rank $2\lambda-1$. Indeed the two remaining covers contribute
$2(\lambda-1)$ strictly positive centered directions by Section 4, and (16)
adds one independent direction. At rank $r$ the maps $P_x f P_z$ lie in
a space of real dimension $2r^2$, so realizing these particular moments
would require $2r^2\ge 2\lambda-1$. A different table on the same
graph could have lower ranks.

There is a local way to impose the ray condition at any pair with
$p_{xz}=\tau(P_xP_z)>0$. Set $a_y=\tau(P_xP_yP_z)$, using real parts, and form
$$
 B_{yw}=M_{P_x,P_z}[y,w]-a_ya_w/p_{xz}.
$$
This is the Schur complement of the identity entry. For complex rays
it is a Gram matrix in the one real direction left after removing the
identity column. Hence
$$
 B_{yy}B_{ww}=B_{yw}^2
$$
for every $y,w$. The unital table violates this equality even for two
distinct common neighbours in a single remaining cover. The centered
projection is injective on their coordinate span when $\lambda>2$,
and Section 4 gives a strictly positive form there. The same equations
apply to either route. Whether they suffice together with the other
ray identities is open.

A different strengthening would add one positive semidefinite
Gram matrix on **all ordered products** $P_xP_y$. The proof makes no
claim about that stronger test. The [finite geometry check](check_geometry.py)
illustrates the incidence counts for small primes. All positivity bounds
above are asymptotic and give no numerical threshold for $q$ here.
