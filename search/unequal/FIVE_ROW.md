# Five rows facing a ten

**Theorem.** Take any five events in a positive context of a three-context
GHZ realization facing a ten. In either field and every dimension,
with arbitrary sizes for the source and third context,
$$
H=3\sum_{i=1}^5\sqrt{p_i}<4.9833,\qquad
9\sum_{i=1}^5 p_i<4.96687889 .
$$
Here and below decimals are exact. No maximality or degree restriction
is required. The argument strengthens the [state-corrected reflection
test](EIGHT_ROW_STRICT.md) by allowing the two parity classes to interact.

## The reflection inequality with a free comparison matrix

Work with any triangle-free extension. Let $Y$ be the five-by-ten matrix
with entries $-1$ on contacts and $+1$ elsewhere. Let $q_j$ be the
probabilities in the ten, $Q=\operatorname{diag}(q_j)$,
$d_j=1-9q_j\ge0$, $\sum_j d_j=1$, and $u_i=3\sqrt{p_i}\le1$.
Write $F$ for the real part of the reflection through the third span
compressed between the two orthonormal event frames, phased toward the
state. It is a contraction. It obeys $F\sqrt q=u/3$ and
$\langle F,Y\sqrt Q\rangle_F=H$ by the state equation and triangle
freedom, as in the [eight-row proof](EIGHT_ROW_STRICT.md#reflection-and-the-variance-threshold).

We may simultaneously flip rows of $Y,F$ by signs in a diagonal
matrix $\Theta$. Use $Y,F$ for the resulting matrices, so
$F\sqrt q=\Theta u/3$. Put
$$
N=9YQY^\top,\qquad v=Y(\mathbf1-d).
$$
For any positive definite comparison matrices $B_0,B$ put
$N_0=B_0^2$, $H_0=\operatorname{tr}(B_0)/3$,
$L=3B^{-1}$ and $e=v-B\Theta u$. Then
$$
162(H_0-H)\ \ge\
27\operatorname{tr}\big[B^{-1}(N_0-N-(B-B_0)^2)\big]+e^\top L e. \tag{1}
$$
Indeed, the matrix $L^{1/2}Y\sqrt Q-L^{-1/2}F$ sends $\sqrt q$ to
$L^{1/2}e/9$. Bound this squared norm by the squared Frobenius norm
and use $FF^\top\preceq I$. This yields
$e^\top L e\le27\operatorname{tr}(B^{-1}N+B)-162H$.
Expanding the square in (1) gives the result by cyclicity of trace.

## Two parity classes

Suppose $H\ge4.9833$. Each $u_i\ge.9833$. Thus each degree to the
ten is three or four. Indeed a smaller degree gives
$9p_i\le45/53$ by the [singleton](EIGHT_ROW_STRICT.md#why-the-singleton-bound-applies-to-an-eleven)
and [degree-two](SIMPLEX.md) bounds. At degree at least five the
neighbor mass $t$ is at least $4/9$ by the cap on the missed events.
The [sector bound](../audit30/input/inputs.md) gives
$9p_i\le9t(1-t)/(1+3t)\le20/21$.

Write $R_2=\sum_{i<j} N_{ij}^2$. We have $R_2<7$.
The sum of singular values of $Y\sqrt Q$ is at least $H$ by contraction.
If one is at least $b=1.16$, the sum is at most
$b+\sqrt{4(5-b^2)}<4.9833$ by Cauchy and monotonicity.
Otherwise take $a=.96$. The [square-root bound](EIGHT_ROW_STRICT.md#reflection-and-the-variance-threshold)
applied to the eigenvalues of $N/9$ gives
$$
H\le5a+\frac{5(1-a^2)}{2a}
-\frac{2R_2/81+5(1-a^2)^2}{2a(a+b)^2},
$$
again too small at $R_2\ge7$.

Let $G=YY^\top$ before any sign flips. Its off-diagonal entries are
two modulo four within a degree class and zero modulo four across
classes. Each changes by at most one in passing to $N$. Thus the
number $m$ of pairs within classes is at most six, and the split
must be one plus four or two plus three, so $m\ge4$. Each entry
in such a pair has $|G_{ij}|=2$, and the other off-diagonals vanish.
For a pair in one class let $z_{ij}$ sum the $d$ weights on columns
whose sign product disagrees with the sign of $G_{ij}$. Then
$|N_{ij}|=1+2z_{ij}$, and $Z=\sum z_{ij}\le(R_2-m)/4<.75$.
Some column therefore agrees on every pair. Flip rows by its signs,
so $N_{ij}=1+2z_{ij}$ within each class off the diagonal.

Take $N_0$ block diagonal with blocks $8I_k+J_k$ on classes of size
$k$, and $B=B_0=\sqrt{N_0}$. Its inverse has negative off-diagonal
entries inside the blocks and zero outside them. Hence $H\le H_0$
by (1). For one plus four this gives $H_0<4.9833$, impossible.
For two plus three,
$$
H_0=\frac{3\sqrt8+\sqrt{10}+\sqrt{11}}3<4.9881 .
$$
In a block of size $k=2,3$ the coefficient of each $z_{ij}$ in
(1) is $108(1/\sqrt8-1/\sqrt{8+k})/k>1.85$. Thus
$$
.90\|e\|^2+1.85Z <.78 .
$$
If two signs of $\Theta$ differ within one class, then
$$
|(B\Theta u)_i-(B\Theta u)_j|=\sqrt8(u_i+u_j),
\qquad 1.9833\le H-3\le u_i+u_j\le2.
$$
This difference lies at distance greater than $1.60$ from
every multiple of four. The row sums of $Y$ differ by a multiple of
four, and the entries of $Yd$ differ by at most $2z_{ij}$. Hence
$|e_i-e_j|>1.60-2Z>0$. This is impossible since
$.45(1.60-2Z)^2+1.85Z>.78$ for every real $Z$.
Consequently signs are constant within each class. Return to the
original signs, keeping all within-class products unchanged.

## Coupling the two classes

Let $r,s$ count rows of degree three and four respectively, with
$\{r,s\}=\{2,3\}$. Within the first class two lists meet in one
position, within the second they meet in two, and across classes
in one. This follows by converting the products $2,2,0$ to Hamming
distances. There is **no common column**. Otherwise the triples
use $2r$ disjoint additional positions. The four-element lists need
three further positions each outside these and the common column.
For $r=3$ only three are available, forcing identical lists.
For $r=2$ the three further triples must meet pairwise in one
position and therefore use at least six of the five available.

For column $j$ write $a_j,b_j$ for the numbers of contacts with
the two classes, respectively. Put
$$
\alpha=2\sum_j d_j a_j/r,\qquad
\beta=2\sum_j d_j(1-b_j/s).
$$
Since $(a_j,b_j)\ne(r,s)$,
$$
2(a_j/r+b_j/s-1)\le a_j(r-a_j)+b_j(s-b_j).
$$
If both counts are endpoints the left side is nonpositive.
Otherwise a fraction strictly between zero and one is bounded by
half its corresponding product on the right. Thus $\alpha-\beta\le Z$
by counting disagreements. Also the mean mixed entry of $N$ satisfies
$$
\overline N_{rs}=\sum_j d_j(1-2a_j/r)(1-2(1-b_j/s))
\ge1-\alpha-\beta,
$$
because the unweighted mixed products vanish.

Keep $B_0$ but now set **all mixed entries of $B$ to $k=1/25$**,
leaving the two diagonal blocks unchanged. On the normalized class
indicators $B$ has matrix
$$
\begin{pmatrix} R & k\sqrt{rs}\\ k\sqrt{rs} & S\end{pmatrix},
\quad R=\sqrt{8+r},\quad S=\sqrt{8+s},\quad
\Delta=RS-rsk^2>0.
$$
It is $\sqrt8 I$ on their orthogonal complement. Thus $B$ is
positive definite. Its inverse has mixed entries $-k/\Delta$,
and off-diagonal entries $(S/\Delta-1/\sqrt8)/r$ in the first
block, with the exchanged formula in the second. The first term
on the right of (1) consequently equals
$$
A_r Z_r+A_s Z_s+M\overline N_{rs}-C ,
$$
where $Z_r+Z_s=Z$ splits the sum by class, and
$$
A_r=\frac{108}r(1/\sqrt8-S/\Delta),\qquad
A_s=\frac{108}s(1/\sqrt8-R/\Delta),\qquad
M=\frac{54rsk}{\Delta},\qquad C=\frac{27rsk^2(R+S)}{\Delta}.
$$
Here $A_r,A_s>1.85$, $1.23<M<1.24$ and $C<.161$.
Thus this term is at least $M(1-2\beta)-C$.

The mean of $v$ on the degree-four class is $3-\beta$.
Since $\Theta=I$ and $5-H\le.0167$, the new $e$ satisfies
$$
\overline e_s\le3-\beta-S(1-.0167/s)-k(r-.0167)<-.25-\beta .
$$
Complete the square against the vector equal to $M/s$ on this
class and zero elsewhere. Using $L^{-1}=B/3$ gives
$$
e^\top L e\ge-2M\overline e_s-M^2 S/(3s).
$$
By (1) and $S/s<1.59$,
$$
.78>162(H_0-H)>1.5(1.23)-.161-1.24^2(1.59)/3>.78,
$$
a contradiction. The mass bound follows by concentrating the
deficit of the five scaled probabilities in $[0,1]$ in one position,
which minimizes the sum of their square roots for a fixed total.

## Application to a six from the eleven

In a maximal completion at $(10,10,11)$ with all directed degrees
at least three, let a member of the eleven see six members of the
ten $B$. Write $T$ for the other ten and $Y$ for the three neighbors
in $T$. **At most one event of $T$ has degree six towards $B$.**

By [the classification](SIX_COMMON.md), only the cases `2-122` and
`2-222` are possible. In each case $Y$ has mass below $.270$. Use
exactly the [first grouping](SIX_FROM_ELEVEN.md#the-same-four-missed-columns)
with $x$ and its second common neighbor separate and the three $y_i$
as singletons. Append the single inequality
$1000\sum_{y\in Y}p_y-270\ge0$ to [the grouped projection
test](SEVEN_SHADOW.md#verification). Two [integer certificates](five_row_mass.json.gz)
give contradictions with residual coordinate bound ten.

Any two events of $T$ seeing six members of $B$ have total probability
below $.177$ by the [two-row bound](MIXED_HIGH_TENS.md).
Neither belongs to $Y$, whose members each have degree three
towards $B$. The remaining five events in $T$ have scaled mass
above $9(1-.270-.177)=4.977$, contradicting the theorem.

Run `python3 -B -S five_row.py` for the [rational comparisons](five_row.py)
and `python3 -B -S five_row_mass.py` for [the two integer checks](five_row_mass.py).
The first proof does not depend on these two certificates. Optional
regeneration of the latter uses `python3 -B five_row_mass.py --generate`.
