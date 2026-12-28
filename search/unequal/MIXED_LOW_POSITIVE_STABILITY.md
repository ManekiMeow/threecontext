# Positive mass beyond every subcubic support

**Theorem.** For two positive tens in any three-context GHZ realization,
write $t_{ij}=\operatorname{Re} f_i^* f_j$ for the state-weighted
direct overlaps. For **any** zero-one matrix $H$ with at most three
ones per row and per column,
$$
E=\sum_{H_{ij}=0}\max(t_{ij},0)>4\cdot10^{-8}.
$$
In particular a row or column has four entries above $4\cdot10^{-10}$
by taking the mask of entries above that threshold. This quantifies
the [positive degree-four theorem](MIXED_LOW_POSITIVE_FOUR.md) for
arbitrary third size, dimension and field. The key step is stability
of the analytic cubic proof, including its last use of individual
third events.

## Reduction to cubic

Suppose $E\le4\cdot10^{-8}$. Remove all selected entries with
$t_{ij}\le0$, which leaves $E$ unchanged. Each row or column still
has a retained entry by the probability floor. The thresholded-support
proof in the linked note works verbatim with total omitted positive
mass $E$ replacing $100u$ in the distinctness argument, $E$ replacing
$9u$ in the leaf estimate and $2E$ replacing $16u$ in the degree-two
estimate. Those arguments require only that selected entries are
actual contacts and that omitted positive overlaps are bounded in
sum. Thus the same noncubic integer tests apply. In one orientation
the total loss across the contact equations is at most $9E$ before
multipliers, and the leaf cap costs at most $75\cdot9\cdot3E$ per
leaf. Run `python3 -B -S mixed_low_positive_stability.py` to verify
that the nine integer upper bounds remain negative. The
[checker](mixed_low_positive_stability.py) checks the contact
multipliers' signs and pays both orientations even when averaged.

## No repeats or triangles

Now $H$ is cubic. Use the notation of the
[analytic cubic proof](../../exclusions/95-cubic-analytic.md) with
$F=\operatorname{Re}(A^*RB)$, $A,B$ the unit-event isometries of
the tens and $R$ reflection across the third-context span.
For a row set
$$
a=-\sum_{H_{ij}=1}g_{ij}\ge 1-e_i/p_i,\qquad
e_i=\sum_{H_{ij}=0}\max(t_{ij},0).
$$
Here $g_{ij}=F_{ij}\sqrt{q_j/p_i}$ and $\sum_i e_i=E$.
The three modified centering formulas in
[the zero-threshold proof](MIXED_LOW_POSITIVE_FOUR.md#the-cubic-equality-argument-at-zero-threshold)
give the following version of inequality (2) of the analytic proof,
with $h=Hg$ and $D_i$ as there.
$$
\frac{63}{26}(2\|g\|^2+\|h\|^2-5)
\ge\frac{26(1+r)^2}{7 D_i}-1-100 e_i/p_i.
$$
Indeed when $a<1$, the derivative on $[a,1]$ of the discarded mean
squares, with weights two and one, is below six. The centered
product has absolute value and derivative at most five there, so
the derivative of its square divided by $D_i\ge2$ is at most 25.
The bound follows from $(6+25)63/26<100$. For $a\ge1$ there is
no loss.

Consequently $\sum p_i L_i\le100 E$ with the $L_i$ of §3 there.
Any repeated pair would force any nine $L_i$ to sum to more than
$1/40$. For nonstars the margin in (3) there is at least one and
each $D_i^+<36$, giving at least $9/(9\cdot36)$ by the same Cauchy
estimate. For stars each displayed lower bound exceeds $1/40$.
Thus $\sum p_i L_i>1/360$ by the cap, impossible. With no repeat,
$G=2I+J-HH^\top$ is a simple cubic graph. A triangle would give
$D_i\le26/7-1$ on a row of probability above $0.027$, while all
$D_i\le26/7$. This also contradicts the preceding inequality
summed with the probabilities, by contraction.

## Completing the square at the cubic extremizer

Write $\eta=\sqrt E\le1/5000$ and define
$$
F_0=J/2-(5I+G)H/6,\qquad
g_*=F_0^\top e^{(i)},\qquad h_*=(\mathbf1-4e^{(i)}+Ge^{(i)})/3
$$
where $e^{(i)}$ is the coordinate vector of the row.
We have $2g_*+H^\top h_*=2\mathbf1-3H^\top e^{(i)}$ and
$2\|g_*\|^2+\|h_*\|^2=5$. The latter follows from
$\|H^\top Ge^{(i)}\|^2=15$ since $G$ is triangle-free, and
$H^\top Ge^{(i)}$ vanishes on the selected entries of row $i$.
Therefore the exact identity
$$
2\|g\|^2+\|h\|^2-5
=2\|g-g_*\|^2+\|h-h_*\|^2+6(a-1)
$$
holds. By singleton and neighborhood contraction, the weighted sum
on the left is at most $-2\sum_j q_j(1-\|F_{:j}\|^2)$.
Since $\sum_i p_i(a-1)\ge-E$, we get
$$
\sum_i p_i\|g-g_*\|^2\le3E,\qquad
\sum_j q_j(1-\|F_{:j}\|^2)\le3E,\qquad
\sum_{H_{ij}=0}|t_{ij}|\le2E.
$$
For the last bound $\sum_{H_{ij}=0}t_{ij}=\sum_i p_i(1-a)\ge0$.

All subsequent matrix norms are Frobenius unless specified.
The transposed model has exactly $F_0^\top$ as target since
$GH=H(2I+J-H^\top H)$. Thus $F_{ij}$ lies between the two
oriented flows at that cell, and the two squared-error bounds and
$p_i,q_j>0.027$ give $\|F-F_0\|\le15\eta$.
Also $\|RB-AF\|^2=\sum_j(1-\|F_{:j}\|^2)\le121E$ since $F$
is the real part. The transposed bound holds too. Hence
$$
\|RA-BF_0^\top\|,\ \|RB-AF_0\|\le26\eta.
$$
In particular $\|F_0 F_0^\top-I\|\le52\eta+(26\eta)^2<1/36$.
Its entries are multiples of $1/36$, so $F_0$ is exactly orthogonal.
The algebra of §4 of the analytic cubic proof now yields
$$
Y_0=(H/3)F_0^\top=(J+G-4I)/9.
$$

Put $T=A^*B$. Its imaginary part has norm at most $11\eta$
because direct and projected overlaps have disjoint support and
$\|\operatorname{Im}(A^*RB)\|\le\|RB-AF\|$.
On selected entries $\operatorname{Re}T=-F$ and $F_0=-1/3$
entrywise there. The real part on omitted entries has norm at
most $2E/0.027$. Thus $\|T-H/3\|\le27\eta$.

## Third events, without counting them

Let $V$ be the third isometry and $X=A^*V$, $W=B^*V$.
Since $RV=V$, we have $\|W-F_0^\top X\|\le26\eta$. Thus
$$
\|Y_0X-TW\|\le53\eta,\qquad
\|A^*RA-Y_0\|\le53\eta,
$$
using operator norms at most one for $T,X,F_0$. For a column
$x$ of $X$ put $I_x=\operatorname{supp}x$. The corresponding
column of $TW$ vanishes on $I_x$ by triangle freedom.

If $I_x$ contains a $G$-edge then all eigenvalues of
$Y_0[I_x,I_x]$ have magnitude at least $1/36$. Indeed on this
set the second eigenvalue of $J+G$ is at most three by restriction
to the complement of the constants. The first eigenvalue is three
for a single edge, $2+\sqrt3$ on three positions with one edge,
and at least $3+4/3$ on three positions with more edges. On four
or more positions the average row sum is at least $4+1/2$.
Therefore
$$
\sum_{I_x\text{ contains an edge}}\|x\|^2
\le(36\cdot53\eta)^2<0.15.
$$
But $XX^*=(I+A^*RA)/2$ has entry of magnitude at least
$1/9-53\eta/2>0.10$ on any $G$-edge. The contributing columns
must have squared norms summing to more than $0.20$, a contradiction.
