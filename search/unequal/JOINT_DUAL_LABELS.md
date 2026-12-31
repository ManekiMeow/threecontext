# Reciprocal simplex labels across both partner contexts

[Builder](joint_dual_labels.py) · [Physical controls](control_dual_labels.py) · [Proposal diagnostics](joint_label_trial.py)

These tests extend the [simplex construction](JOINT_SIMPLEX.md).
The three routines in this note add no variables to the indicated input models. All apply to a positive
state-weighted realization over either field and any triangle-free extension,
including added edges of zero amplitude. The arguments use orthogonal
projections $P_i$ onto the event vectors and $P_C=\sum_{i\in C}P_i$ for a
context. They apply before any averaging. Use real parts of Hermitian products
for the real Gram matrix, with the usual factor ten and the root-degree
indicator inside the average over roots and physical orders.

## Two sets of partners in one matrix

Fix an order $A,B,T$ of sizes $a,b,c$, a root $x\in A$ with exact degree
$d=(|W|,|Y|)$, where $W=N_B(x)$ and $Y=N_T(x)$. Choose $S=W$ or
$S=B\setminus W$ and set $m=|S|>0$. Write $F(I)=\sum_{u\in I}f_u$.
In a real auxiliary space take a unit vector $e$ and orthogonal to it
simplex vectors $w_u$ for $u\in S$, with
$w_u\cdot w_v=m[u=v]-1$. These exist by centering the coordinate vectors
and multiplying by $\sqrt m$.

For integers $p,q>0$ assign $(D,N)=(q,p)$ on $A-\{x\}$ and
$(D,N)=(p,q)$ on $T$. To each partner $y$ in these two sets with
$M_y=N_B(y)\cap S$ of size $h>0$ assign the column
$$
 U_y=f_y\otimes\left(hD e+N\sum_{u\in M_y}w_u\right).
$$
All these columns are mutually orthogonal. Same-context events are
orthogonal. Across contexts an intersection of the masks forces
orthogonality by triangle freedom. If the masks are disjoint, the
auxiliary inner product vanishes since it is $hk(qp-pq)$ for mask
sizes $h,k$. Each diagonal is
$[h^2D^2+h(m-h)N^2]\|f_y\|^2$. Aggregate by side and $h$, optionally
retaining $|N_B(y)\setminus S|$ as a third key.

Prepend the nine columns $V_i\otimes e$ for
$$
 V=(\psi,f_x,F(W),F(Y),P_Bf_x,P_Tf_x,P_T F(W),P_B F(Y),P_TP_Bf_x)
$$
and two more columns $L(v)=\sum_{u\in S}P_u v\otimes w_u$ for
$v=F(S)$ and $v=P_Bf_x$ on hits or $v=P_B F(Y)$ on misses.
Both vectors are supported on $S$. On misses this uses triangle freedom
between $W$ and $Y$. The Gram of the last two columns is $m-1$ times
the ordinary Gram of their arguments by orthogonality in $B$. They are
orthogonal to all nine ordinary columns. The mixed products with $U_y$
are $hD(V_i,f_y)$ and $N(m-h)(v,f_y)$ respectively. Indeed $f_y$
is orthogonal to all events in $S\setminus M_y$, and every member of
the mask has simplex inner product $m-h$ with the mask sum.

The first nine columns use the first eight vectors of twice.root and
the state, fixed by all three context projections. The nine mixed
products use joint_refine.marks. For partners in $T$, use the order
$A,T,B$, reverse the degree, swap the two neighbor sums, swap the two
first projections, and swap the two projected sums. In the last product
$P_Tf_y=f_y$ removes the outer projection. Convert pair averages into
sums by multiplying by $a-1$ on the first side and $c$ on the second.

Call `joint_dual_labels.block(s,o,d,missed,p,q,refine)` after building
with `twice=True`. The result is the ordered partner keys and the
integer-coefficient matrix. The `apply` wrapper can append the base and partially centered tests at selected roots.
When $p=q=1$, the partner labels reduce up to a common scale and
isometry to mask incidence vectors. The reciprocal scales allow
different weights for the two sides without introducing the unknown
products between opposite partners.

## Removing centered components

Drop the second simplex leader. For an event $y$ with positive mask size
define
$$
 R_y=\sum_{u\in M_y}\left(P_y f_u-\frac{P_y F(S)}h\right)\otimes w_u.
$$
This definition also allows $y=x$ when $S=W$. This is the projection
of $L(F(S))$ onto the line of $y$ tensored with the subspace generated
by the differences of labels in $M_y$. Indeed the simplex products on
centered coefficients are $m$ times the usual ones. Hence
$$
 (R_y,L(F(S)))=\|R_y\|^2
 =m\left(\sum_{u\in M_y}\|P_y f_u\|^2
       -\frac{\|P_y F(S)\|^2}{h}\right).
$$
Distinct $R_y$ are orthogonal. For disjoint masks all cross-products
of simplex labels equal $-1$ and the centered coefficients sum to zero.
For intersecting masks the event lines are orthogonal. The same reasons
give orthogonality to every partner $U_z$ with $z\ne y$, and on $U_y$
the mask-sum product is constant. All nine ordinary products vanish.
Subtracting any collection of the $R_y$ from the leader thus deducts
exactly their squared norms from its diagonal and changes nothing else.

* `joint_dual_labels.partial` has the same arguments as the basic block.
  For hits remove $R_x$, using the reversed edge energy and the floor
  $\|f_x\|^2/m$. For misses remove all $R_y$ with $y\in Y$. Each such
  partner has its full list in $S$ and $P_y F(S)=f_y$. The floor sum
  therefore uses the $x,y$ edge masses divided by $d_B(y)$. The energy
  sum uses the pair $x,u$ with $u\in B$, by projecting $f_u$ onto the
  common neighbors of $x,u$ in $T$. No edge can have a common neighbor.
* `joint_dual_labels.centered(s,blocks,o,d,p,q,refine)` uses hits only,
  taking blocks from `joint_simplex.apply(s)` with `paths=True` and the flow variables already present. Use this version for $m\ge2$. Remove
  $R_x$ and every partner component. The spread leader already removes
  $R_x$ since the mask of $x$ is the whole simplex. Write $\nu$ for
  the paths diagonal with key (side,h,1). The corresponding spread
  diagonal divided by its denominator is $mE-\nu$. Deduct that minus
  $(m-h)\nu/h$ for each such group to remove all partner components.

Both centered routines clear denominators by scaling the whole matrix.

## Verification and performance on earlier proposals

Run `python3 -B -S control_dual_labels.py`. The control reconstructs the
tensor columns from individual events and checks the entries and positive
semidefiniteness by integer arithmetic. It uses H33 and its asymmetric
and refined versions. The counts across the three variants are 400
matrices and 106,607 entries.

Test the basic and partially centered conditions on a saved proposal with
`python3 -B joint_label_trial.py MODEL FILE.npz` where `MODEL` is
`witness`, `hub` or `sectors`. Use the corresponding proposal builder.
The diagnostic reads the leading coordinates from the common two-root
model, retains the third label key, divides each partner column by
$hD$ and removes the overall denominator factor. For each root degree
and ordered size triple use the least eigenvalue over
$p/q=1/2,1,2$. Count it as a violation below $-10^{-5}$.
Each column below counts ordered size and root degree combinations.

| Earlier numerical proposal | Combinations | Base hits | Partial hits | Base misses | Partial misses |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Minimum three](JOINT_SIX.md#result-of-the-witness-test) | 36 | 29 | 30 | 24 | 26 |
| [Twos only in the eleven](JOINT_LOW.md#result-of-the-center-test) | 17 | 3 | 3 | 0 | 0 |

For the first proposal the worst partial-hit eigenvalue was about
$-0.0006325$ at order $(10,11,10)$, degree $(3,5)$. The worst partial
miss was $-0.0005465$ at order $(10,10,11)$, degree $(3,6)$.
For the second proposal the worst partial hit was $-0.0006083$
at order $(11,10,10)$, degree $(3,3)$. Negative values at specific
numerical points give a reason to include the tests in a future solve.
They give no exclusion. The [3,602-profile test](JOINT_SECTORS.md)
does not impose these tests.
