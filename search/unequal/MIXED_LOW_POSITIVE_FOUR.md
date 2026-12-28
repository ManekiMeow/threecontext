# Four positive entries in a line and 27 above a threshold

**Theorem.** In a positive three-context GHZ realization with two tens,
write $t_{ij}=\operatorname{Re} f_i^* f_j$ between the tens, using
state-weighted events. In any dimension, over either field and for
any size of the third context,

* some row or column has at least **four strictly positive** entries,
* at least **27 entries exceed $1/6000000$**,
* if at most 27 exceed this threshold, four of those exceeding it
  occur in one row or column.

The first conclusion strengthens Theorem 3.22e by ignoring every
negative or purely imaginary overlap. The last two quantify the
entry count from [five rows](MIXED_LOW_POSITIVE_FIVE.md).

## Thresholded support

Take $0\le u\le1/6000000$ and let $H_{ij}=1_{t_{ij}>u}$.
Use $s_i=\sqrt{p_i}$, $b_j=\sqrt{q_j}$ and $F$ the real part of the
reflection compression through the third context. Thus $Fb=s$,
$F^\top s=b$, $F$ is contractive, and $s_i F_{ij} b_j=-t_{ij}$
on every direct contact. Put
$$
\Sigma=J-2H,\qquad Z=3\operatorname{diag}(s)\Sigma\operatorname{diag}(b).
$$
Since $\sum_{ij} t_{ij}=1$ we have
$\langle Z,F\rangle=3+6\sum_{H_{ij}=1}t_{ij}\ge9-600u$.
Writing $d^2=\|F\|_F^2-9$ gives
$$
\|F-Z\|_F^2\le d^2+1200u,\qquad FF^\top\succeq d^2 I.
$$
The second bound comes from the trace of $I-FF^\top$.

No two rows or two columns of $H$ coincide. Indeed if two rows
coincide then $Z^\top$ kills a unit vector $v$. The squared norm of
$(F-Z)^\top v$ is at least $d^2$, hence on $v^\perp$ the operator
norm of $(F-Z)^\top$ is at most $\sqrt{1200u}$. It follows that
$\|Z\|_{op}^2\le(1+\sqrt{1200u})^2<1.03$.
But the two parallel rows cost $9(p_i+p_k)\le1.03$. The other eight
rows thus have total deficit $\sum(1-9p_i)\le0.03$.
Among them take a same-degree-parity pair $i,k$.
Its unweighted sign product has magnitude at least two by parity.
Weighting by $9q_j$ changes this by at most one by the deficit sum.
Hence $|(ZZ^\top)_{ik}|\ge\sqrt{p_i p_k}\ge0.97/9$.
This contradicts positivity of $1.03I-ZZ^\top$, whose two indicated
diagonal entries are at most $0.06$. Transpose for columns.

Each line retains an entry by the state equation and the
[probability floor](TT_HIGH_STRICT.md). At degree two the
[positive simplex bound](MIXED_LOW_POSITIVE_FIVE.md#five-rows-with-small-omitted-mass)
gives $p_i\le 2209/23425+16u$, so $1-9p_i>0.15$.
At degree one write $x=p_i$, $y=q_j$ for the sole retained column's
probability, $e=9u$. Then $t_{ij}\ge x-e$. The unit vector
$V=2P_A g_j+2P_C g_j-g_j$ of the
[subcubic proof](../../exclusions/96-subcubic-independent.md#1-weights-and-degree-counts)
has state product $3\sqrt y$ and product with the unit row
equal to that of $g_j$, by triangle freedom. Projecting away
the state gives
$$
(1-3y)x-e\le \sqrt{x(1-x)y(1-9y)}.
$$
Since $y(1-9y)\le(1-3y)^2/24$ and $1-3y\ge2/3$, squaring
$x-3e/2\le\sqrt{x(1-x)/24}$ when the left side is positive yields
$x\le1/25+3e$. This costs more than $0.63$ in deficit.
Thus at most one line on each side has degree one, and then
at most two more on that side have degree two.

## The noncubic tests with a charged error

Suppose all degrees are at most three. Use the
[nine integer tests](../../exclusions/96-subcubic-independent.md)
for the nonregular cases, with $H$ in place of the incidence matrix.
All the counting arguments apply by distinctness of the lists and
the degree bounds just proved. The reflected flow
$g_{ij}=F_{ij}b_j/s_i$ still has total one, contraction and
reversal symmetry. Only two conditions in the tests need adjustment.

1. With $w_i=9p_i$, the contact equation for any row becomes
   $$
   w_i\left(1+\sum_{j:H_{ij}=1}g_{ij}\right)
      =9\sum_{j:H_{ij}=0}t_{ij}\le 9\cdot9u .
   $$
   The left sides are summed by profile. **Every multiplier on
   these equations is negative** in the existing certificates.
   Thus the loss over one orientation is bounded by $810u$ times
   the largest absolute such multiplier.
2. The leaf cap $27-75w_i\ge0$ now has loss at most
   $75\cdot9\cdot3\cdot9u$ per leaf, before multiplying by its
   nonnegative multiplier. The degree-two cap in the tests is
   weaker than the one above, so it remains exact.

For $u=0$ all nine contradictions therefore survive. For $u>0$ with
at most 27 retained entries, $30-|H|\ge3$, so only the first three
tests are needed. Their strict margins absorb both losses. Recheck
with `python3 -B -S mixed_low_positive_four.py`. The
[checker](mixed_low_positive_four.py) imports the original integer
verifier, identifies each profile's entire contact equation, checks
the signs and pays both losses with $u=1/6000000$.
When the two orientations are averaged only one orientation's
bound is needed. No new optimization or data are required.

## The cubic equality argument at zero threshold

The regular case need only be addressed at $u=0$.
Use the [analytic cubic proof](../../exclusions/95-cubic-analytic.md)
with this $H$. For row $i$ put $a=-\sum_{j:H_{ij}=1} g_{ij}\ge1$.
In the notation of its §2 the centering identities become
$$
\begin{aligned}
\|g\|^2-\|g_\circ\|^2 &=a^2/3+(1+a)^2/7,\\
\|h\|^2-\|h_\circ\|^2 &=a^2+(3+a)^2/9,\\
z_\circ^\top h_\circ-c_\circ^\top g_\circ
 &=2ra/3+(9+2r)(1+a)/7-(3+a)/3 .
\end{aligned}
$$
Indeed $h_i=-a$, $\sum h=3$, and the two sums of $c$ are
$-2r,9+2r$. All three right sides are strictly increasing for
$a\ge1$, the last starting at $(26/21)(1+r)>0$.
Thus inequality (2) there remains valid, strictly if $a>1$.
The no-repeat argument in §3 uses only that inequality, contraction,
distinctness and the probability cap. Hence §4 again forces equality
at every row, in particular $a=1$. This gives $t_{ij}=0$ at every
omitted position since all omitted entries are nonpositive.

As in §4 the real reflection compression is then orthogonal. The
full complex compression is a contraction, so it has no imaginary
part. Because the direct and projected overlaps have disjoint
supports, the direct overlaps are now real as well. Thus $H$ is
the actual support and the original cubic contradiction applies.

Finally at $u=1/6000000$ the five-row theorem allows at most four
lines of degree at most two on either side. Without a leaf this
requires at least $4\cdot2+6\cdot3=26$ retained entries. With a
leaf the bound is $1+2\cdot2+7\cdot3=26$. On the side with a
degree at least four, either bound increases by one. This proves
both threshold conclusions.
