# An upper bound of 48 edges between two tens

**Theorem.** In every three-context GHZ realization with two positive
tens, any triangle-free extension has at most **48** edges between
them. The third context has arbitrary size and weights. The statement
holds over both fields and in every dimension. Combined with the
[lower bound](TT_30.md) this gives a window of 30 to 48 edges, including
the actual support.

This proof uses just the two tens. The third context enters as a
projection with its orthogonal summands supported on zero rectangles.

## Averaging the two marks

Scale the state and the weighted vectors by three, so the state has
squared norm nine. In this note $p_i$ is the **scaled** mass, at most
one. Choose the row side uniformly and an unordered pair of its rows
uniformly. Order the two marks by degrees $d\le e$ with ties broken
arbitrarily. Write $m$ for their number of common columns.

Use $1\le d\le e\le8$ by [the singleton argument](NO_CONSECUTIVE.md),
$\max(0,d+e-10)\le m\le\min(d-[d=e],5)$ by
[the common-list bound](COMMON.md) and distinctness. Identical lists
would merge to leave a nine facing a ten. If $d=1$ then $e\ge3$ by
[Theorem 3.93w](../../exclusions/45-leaf-edge.md).

For each $(d,e,m)$ take its probability $t$ and all the following
entries averaged with the indicator of this profile, without dividing
by $t$. Use the two individual marks and the nonempty column cells
of sizes $10-d-e+m,d-m,e-m,m$, indexed by contact masks $0,1,2,3$.
Each vector is the sum over its cell. Let $X$ be their real Gram
matrix and $W$ the Gram matrix after orthogonal projection to the
third context, taking real parts after projection. Use the following
necessary conditions.

* The diagonal of $X$ is the mass, bounded by the cell size times
  $t$. The column masses sum to $9t$. The two marks use also the
  [leaf](../audit30/input/inputs.md) and [degree-two](SIMPLEX.md)
  caps $9t/25$ and $19881t/23425$ when applicable. Distinct cells
  of the same side and noncontacts have zero unprojected product.
* $X-W$ is positive semidefinite by complementary projection. Split
  $W$ as four positive semidefinite matrices, projecting separately
  onto third events with each of the four contact masks on the marks.
  For mask $h$, only the marks in $h$ and the column cells disjoint
  from $h$ can contribute. If no column is allowed the mask cannot
  occur, by positivity and the state sum.
* In both matrices the sum of any row against all column cells is
  its mass. This follows since the column sum is the state, fixed
  by the projection.

## Linking the two orientations

Now take $i,j$ in random order among the marks, $d$ the degree of
$i$, $N_i,N_j$ their lists and $K=N_i\cap N_j$. Write $X(S,T)$
and $W(S,T)$ for sums on sets, abbreviating singletons. Each
displayed equality below is in **expectation**, over the two
orientations and both orders. The first three also hold conditionally
on $d$:
$$
\begin{aligned}
9p_j+p_i&=9,\\
9W(i,j)+W(i,i)&=p_i,\\
9X(j,K)+p_i&=p(N_i).
\end{aligned}
$$
Indeed sum over the nine choices of $j$ at fixed $i$. In the last
line each column in $N_i$ contributes its mass less the product
against $i$, since only its neighbors contribute.

The unconditional identities are
$$
\begin{aligned}
10p_i&=9,& p(N_i)&=d p_i,\\
9m&=d(d-1),& 9p(K)&=d(d-1)p_i,\\
9X(i,K)&=(d-1)p_i,&9W(i,N_j)&=d p_i,\\
9mW(i,j)+dW(i,i)&=W(N_i,N_i),\\
9m(m-1)W(i,j)+d(d-1)W(i,i)&=9W(K,K).
\end{aligned}
$$
The first lines count incidences and ordered pairs of neighbors,
switching sides. In the $X(i,K)$ sum each incidence at a column
$b$ has $d_b-1$ choices of the other row, and its products sum to
$p_b$ over the incident rows. For $W(i,N_j)$ include $j=i$ at zero
cost by triangle freedom, then sum over $i$ to get the mass of each
column. In the penultimate line count each ordered pair with a
common neighbor, including coincident endpoints. For the last line
expand $W(K,K)$ over ordered column pairs $b,b'$. A distinct pair
with $h$ common rows occurs $h(h-1)$ times in the sum over distinct
$i,j$. A repeated column occurs $d_b(d_b-1)$ times. Swapping the
two sides proves the identity.

Finally the expected inequality
$$
9W(N_i,N_j)+W(N_i,N_i)\le d^2 p_i
$$
is the contraction of the third projection on the vector
$\sum_b d_b f_b$ on the column side, since $\sum_i f(N_i)=\sum_b d_b f_b$.
In the checker each link sums **both** orders, so the total weight is
two and the number of edges is five times the summed degree.

## The three averaged tests and two remaining cases

The first integer dual excludes 50 or more edges. At 49 take all
nondecreasing degree sequences on one side with this sum and total
mass capacity at least nine. Use the preceding caps for degrees
one and two, one for degrees three and four, and
$$
\frac{(d-1)(10-d)}{3(d+2)}
$$
for $d\ge5$. In fact the unscaled neighbor mass is at least
$(d-1)/9$, and the [sector bound](../audit30/input/inputs.md)
$9s(1-s)/(1+3s)$ on the scaled mass decreases from $s=1/3$
onwards. These rational tests leave 50 sequences.

For each allowed sequence $P$ with degree multiplicities $P_d$ use
its probability $\lambda_P$ on the chosen side and its corresponding
total mass $w_{P,d}$ in degree $d$, weighted by the indicator of $P$.
Thus $0\le w_{P,d}\le P_d\lambda_P$ and $\sum_d w_{P,d}=9\lambda_P$.
For ordered marks of degrees $d,h$, the probability and first mass
in expectation with that indicator are respectively
$$
\sum_P \frac{P_d(P_h-[h=d])\lambda_P}{90},
\qquad
\sum_P \frac{(P_h-[h=d])w_{P,d}}{90}.
$$
Match these to the profile averages. With one side fixed, use the
mean of that side's expression and the other side's expression.

Put $A=(4,5^9)$ and $B=(4^2,5^7,6)$. The second dual excludes the case of neither
side being $A$. The third excludes one side $A$ opposite anything
outside $\{A,B\}$. This leaves $(A,A)$ and $(B,A)$. Apply the
[full degree-label reflected flow](TT_29.md) to each, with no cycle
assumptions. Its coordinate bound 100 is still valid, since the
largest degree is six and the group energies are at most $9\cdot6$.

Run `python3 -B -S upper_48.py` for the [checker](upper_48.py) and
[five certificates](upper_48.json.gz). For the first three the
[integer residual check](MODEL.md) uses bound ten. Each matrix
entry is bounded by nine by Cauchy, and the same bound holds for
all masses and sequence variables. The last two use the Lorentz
checks and reconstruction of the column multipliers
as in [the lower bound](TT_30.md). Optional regeneration uses
`--generate`.
