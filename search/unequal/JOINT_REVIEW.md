# Independent algebra checks at 31 events

[Core](review_joint.py) · [Columns](review_joint_columns.py) ·
[Degree-local bounds](review_joint_localize.py) · [An additional defect inequality](JOINT_REVIEW_DEFECT.md)

I checked the newer matrix formulas in the directional model in two ways.
First I derived them from actual columns, keeping complex conjugation
until the final real part. Then I substituted a fixed, exactly specified
formal Hermitian example of the required sizes into the production
assemblers. The second check exercises equalities and entry formulas. It
does **not** check positivity on that input. The positive controls for the
degree-local bounds use H33 and two genuine refinements.

This is a focused check of necessary conditions. It gives no new
exclusion, proof of all the inherited results, or independent integer
separator replay. In particular it uses the previous probability,
spectral and minimality lemmas as hypotheses wherever needed.

## Why use a formal space

The model must work even when two equal-sized contexts have different
degrees, the amplitudes have phases, the extension contains extra zero
edges, and different root degrees share a clipped label. Testing all
these effects at $(10,10,11)$ does not require a quantum realization.
For algebraic equalities we may use the quotient of a **indefinite**
Hermitian form by its radical. Orthogonal positive lines still have
well-defined self-adjoint projections. The identities of sums and
products used below make sense there.

The 31 columns have labels $A_0,\dots,A_9,B_0,\dots,B_9,C_0,\dots,C_{10}$.
Subscripts on $A,B$ are taken modulo ten. Join $A_i$ to the next
$5,4,4,3,\dots,3$ consecutive positions of $B$ respectively, starting
at $B_i$. Join $C_h$ to $A_{h+1},\dots,A_{h+k}$ and
$B_h,\dots,B_{h-l+1}$ with the eleven pairs $(k,l)$ given by

$$
(4,4)^{\times 6},\ (3,5),\ (4,3),\ (3,4),\ (4,4),\ (5,3).
$$

The resulting contact totals are $34,43,43$. There are two events
of type X, eight of type Y and two of type Z in the
[directional notation](joint_five.py). The core script checks
maximal triangle freedom, distinct lists and admission of all 443
observed ordered pair profiles by the 3–5 screening rules.

Choose nonconstant positive rational masses of total one per context.
On each of the three support blocks assign Gaussian rational entries
off a spanning tree, then solve the row and column sums by leaf
elimination. The two marginals are the masses. In-context blocks are
diagonal, and reversed cross blocks are adjoints. Pairing every column
with the sum of any context now gives the same answer, so the three
sums agree modulo the radical. At least one edge has zero amplitude
and some have nonzero imaginary parts. A negative two-by-two principal
minor witnesses indefiniteness.

Use the actual profile assembly restricted to the observed sample.
Every coordinate in the tested subsystems is assigned by physical
sums over this one graph, averaging over both orders of the tens.
The script reconstructs the marked marginals of up to four positions
directly, including the probability and real overlap marks. It checks
whether equivalent ways of naming a shared coordinate give equal
values. All calculations use integers or fractions.

## Direct derivations for the newest families

Use $f_i$ of squared norm $p_i$, $\sum_{i\in A}f_i=\psi$ in each
context, $P_i=f_i f_i^*/p_i$, $P_D=\sum_{i\in D}P_i$ on one context,
$t_i=10p_i$, and $\langle u,v\rangle=u^*v$. In every PSD assertion
below the space is an actual Hilbert space. The complex formal
example checks only the algebra.

### Ordinary and simplex columns

At $i\in A$ write $L=N_B(i)$, $m=|L|$, $R=\sum_{b\in L}f_b$,
$T=\sum_{c\in N_C(i)}f_c$, $V=P_B f_i$. In $A\setminus\{i\}$ and
$C$ separately form the groups $G$ of multiplicity
$h=|N_B(y)\cap L|>0$. Use four lists of columns at slots $b\in L$,

$$
F_b=f_b,\qquad H_b=P_b f_i,\qquad
Y^0_{Gb}=\frac1h\sum_{y\in G\cap N(b)} f_y,\qquad
Y^1_{Gb}=P_G f_b .
$$

Their ordinary sums are $R,V,X_G^0=\sum_{y\in G}f_y$ and
$X_G^1=P_G R$. Also put $J_b=P_i f_b$, whose sum is $f_i$.
For any two lists use the exact identity

$$
\sum_{b<c}\langle U_b-U_c,W_b-W_c\rangle
=m\sum_b\langle U_b,W_b\rangle
-\left\langle \sum_b U_b,\sum_b W_b\right\rangle .
$$

This proves the simplex test directly by a sum of Grams of differences.
On opposite sides the same-slot group products are zero by triangle
freedom, giving minus the ordinary product. Ordinary products also
vanish when the two multiplicities sum to more than $m$, since every
pair of masks then intersects. In one group the same-slot products
summed over $b$ are $\|X_G^0\|^2/h$, $\langle X_G^0,X_G^1\rangle/h$
and $\sum_b\|P_G f_b\|^2$ respectively. Distinct groups on one side
are orthogonal. This argument also explains why the zero-order spread
column can be omitted at $h=m$. The first-order column may survive.

The two-sided extension uses $\psi-f_i,R-f_i,T-f_i$ and the ordinary
group columns. For the projected version keep the $A$ groups and
$\psi-f_i$ with $P_A T-f_i,P_A P_C R$. In the energy test add
$f_i,V$ in the first case, $f_i,P_A V$ in the second, and $P_C V$
with the $C$ groups. For the coupled spread test take $H,J,F-J$
and both orders of the $Y$ columns. Further projection appends
$P_A H,P_C H$ to the indicated group sums. The displayed difference
identity applies without change. In particular the opposite-side
product of $P_A H$ with $\sum_{G\subseteq C} Y_G^0$ is
$\langle P_A V,T\rangle-p_i$, since the ordinary sum of those $C$
columns is $\psi-T$. This specific equality needs maximality, which
identifies multiplicity zero in $C$ with $N_C(i)$.

For the weighted Gram take a separate copy of the slot for each
group, the singleton $i$, and the leftover weight. In slot $b$ the
group weight is $\lambda_{bG}=\|P_G f_b\|^2/p_b$. The weights sum
to at most one before adding the leftover, since all $A,C$ neighbors
of $b$ are mutually orthogonal. Multiply the Gram of $f_b,H_b$ by
each weight, with the $H$ column common to all groups. The mixed
entry is the sum of $\lambda_{bG}\operatorname{Re}\langle f_b,f_i\rangle$.
For multiplicity one this equals
$\operatorname{Re}\langle V,P_G R\rangle$, since each $y\in G$
sees one slot and $P_bP_yP_b$ is a scalar multiple of $P_b$.
For the edge covariance use the same difference identity on the scalar
lists $|\langle g_b,g_i\rangle|^2$, $10\langle f_b,f_i\rangle$,
$t_b$, with $g_b=f_b/\sqrt{p_b}$.

One correction to the [rectangle covariance proof](JOINT_RECTANGLE_COV.md)
was needed. Treating the overlap as real before the outer product
would give a different diagonal on complex inputs. Use the real part
of the Hermitian product throughout. For example $1+i,1-i$ have
squared moduli of total four, whereas their squared real parts total
two. This correction makes the same `path_edge` coordinate serve all
three arguments. The model coefficients are unchanged.

### Terminal and harmonic columns

For $z,w$ distinct in $B$, count class members reaching $w$ or
reaching both, and append the indicators of the class of $z$.
Weight the outer product by $10-9t_z\ge0$. For distinct terminals
with $n$ common neighbors, the permissible $z$ set is all of $B$,
one list, or the intersection depending on the two flags. Each
$z$ allows $n$ choices of $w$ less one exactly on the intersection.
This is the term $nD(\text{allowed})-D(\text{common})$.

For a terminal $i$ in $A$ or $C$ let $Y$ be the opposite side.
Take $\Phi_i=(\psi,f_i,R_i,T_i,P_B f_i)$ with $R_i,T_i$ the two
list sums toward $B,Y$. In slot $z$ sum
$1_{i\sim z}(I-P_z)\Phi_i$ by terminal class. Apply the difference
identity across all $b=|B|$ slots. The subtracted projection summed
on $N_B(i)$ has columns $(R_i,P_Bf_i,R_i,0,P_B f_i)$ by triangle
freedom. This reconstructs the centered terminal block.

The harmonic tests tensor the original columns, or $(1,t_i)$, with
signed contrasts on disjoint pairs of positions. For a list $D$ and
a matching use $\prod_{(u,v)}(1_{u\in D}-1_{v\in D})$. A nonzero
product of two such coordinates uses only edges from the common cell
to its complement outside both lists, with sign $+1$, or between the
two private cells, with sign $-1$. Choosing both sets of edges and
matching their endpoints gives the kernel formula. Removing a common
endpoint leaves the two list indicators restricted to the remaining
positions and the two orthogonal projected parts $P_z\Phi_i$ and
$(I-P_z)\Phi_i$. Product kernels on two different targets use
independent matchings. The checker sums literal matchings at levels
one and two for all admissible counts on 9, 10 and 11 positions.

### Bounds relative to the frequency of a degree

In `joint_five.localize` every tested coordinate has the form
$\mathbb E[1_{d(i)=d}\xi_i]$. If $|\xi_i|\le u$, both signed
expressions $u\Pr(d(i)=d)\pm\mathbb E[1_{d(i)=d}\xi_i]$ are
nonnegative, also when the class is absent.

* Every projection word on a unit vector has norm at most one.
  For `inc_A` the initial columns are events and list sums of norm
  at most one. Further projections are contractions.
* For `simplex` the ordinary group columns have norm at most one.
  Split norm coordinates use $\|P_G R\|^2\le1$, and split energies
  use $\sum_b\|P_G f_b\|^2\le\sum_b p_b\le1$. All have scale ten.
* For `simplex_energy`, the mixed products obey the same bound.
  The signed weighted sum has modulus at most
  $\sum_{b\in L}|\langle f_b,f_i\rangle|\le\|R\|\|f_i\|$
  by Bessel and Cauchy. The projected slot norms sum to at most
  $\sum_b\|P_b f_i\|^2\le1$. Again the scale is ten.
* For `rect_mix` use
  $\left|\sum_b t_b X_b\right|^2\le t_i\sum_b t_b^3
  \le (10/9)^3\,10<16$ by $t_b\le10/9$ and orthogonality.
  Here $X_b=10 f_b^*f_i$.

The companion [positive control](review_joint_localize.py) reconstructs
the five affected families and checks each signed row against the
empirical frequency of the *ordered* degree. The simplex and energy
coordinates in this check use direct group sums.

## Replay and scope

Run with assertions enabled in this directory.

```sh
python3 -B -S review_joint.py
python3 -B -S review_joint_columns.py
python3 -B -S review_joint_localize.py
```

The second command includes the first. These checks cover 9,197
coordinates, 2,949 initial equalities, 1,164 further core equalities,
112 split-rectangle and 252 simplex equalities on the formal input.
There are 10,323 basic simplex, 5,878 two-sided and 15,056 energy
matrix entries. The checks also compare the terminal and harmonic
entries, full population products, rectangle and residual Grams,
tensor products and the frequency and fixed-count conditions for
X,Y,Z. They exercise the degree range 3–5 on one asymmetric example.
They do not require its indefinite form to satisfy PSD conditions
or probability cuts derived from PSD. On H33 and its two labelled
refinements the degree-local signed inequalities hold in all 276,
1,236 and 3,016 rows respectively.


## Full restricted assembly

The additional [assembly check](review_joint_strong.py) uses the same
formal input and the actual `joint_five.model` entry point. The only
substitution is to supply the observed 443 records. The test verifies
that these are all admitted first. It fixes the true counts X=2, Y=8,
Z=2 and $E_{AB}=34$, then also appends the local bounds and four-cycle
rows. All 11,313 coordinates are assigned, and all 4,786 assembled
equalities vanish exactly. In particular this exercises the clipped
population and incidence identities in the presence of fives.
This test deliberately leaves the rest of the profile catalogue out.

For a separate entry check of the rescaled pairs use the signed
components of the [two-tens construction](TT_HIGH_RESIDUAL.md).
For the $R$ choice at $i$, take $w=1-9p_i$ and for the $Z$ choice
take $w=9p_i$. Divide the source list by $\sqrt w$ and multiply
the partner lists by $10\sqrt w$. Then the three multipliers on
the actual inner products are $1/w,10,100w$. Compute these products
directly, including the sign difference of the two merged components
for marks from different contexts. This checks 34,236 entries.
The separate limiting convention at $w=0$ is unnecessary here
since the formal masses are strictly between 0 and $1/9$.

For the quotient and neighborhood checks, keep the same physical
labels through every operation. Center each class sum off the state
and project onto each context to reconstruct the quotient blocks.
On a nonedge $i,j$ between $A,B$ take the four columns
$P_B P_C f_i,(I-P_A)P_B f_i,(I-P_A)P_C f_i,P_C P_B f_i$.
Take inner products with $f_j$, append $p_i p_j$ in the slot
labelled by the partner class, and scale the resulting real Gram
by $100/(p_i p_j)$. This gives the incidence Gram split by partner.
These checks compare 3,598 entries.

For class $g$ and position $j$ in target $X$, let $n_{gj}$ count
members of $g$ adjacent to $j$, using $j$ itself in its own context.
Use $Y_{gX}=\sum_{j\in X}n_{gj}f_j$ and
$q_{gX}=\sum_{j\in X}n_{gj}$. The frame block is checked with
$90Y_{gX}-r_Xq_{gX}\psi$ for $r_X=9$ on a ten and 8 on the eleven.
Separate state and off-state components. Use the frame bound 41 on
the off-state part, and 60 on the state part by three-term Cauchy,
with the frame operator scaled by 20. The remaining within-target
correction is the Gram of the differences $n_{gj}-n_{gk}$ weighted
by $19(10-9t_j)(10-9t_k)$ over unordered $j,k\in X$.
Indeed $\sum_{j<k}D_jD_k(n_j-n_k)^2=(\sum D_j)\sum D_j n_j^2
-(\sum D_jn_j)^2$. This gives the frame block without expanding
the same expressions as the assembler. Together with the literal
root and neighborhood projection columns, 12,520 entries agree.

Run `python3 -B -S review_joint_strong.py`. This command and the
earlier column check overlap. Their counts should not be added as
numbers of different constraints. No positivity claim is made for
this formal assignment.

## Directed two-edge paths and list intersections

Run `python3 -B -S review_joint_paths.py` for a separate
[check of the path rows](review_joint_paths.py) on the same formal
input. For each physical root and each eligible intermediate event,
follow every possible last event. Accumulate the corresponding
[marked sums](JOINT_TRIPLES_STARS.md) and compare to both formulas
for each sum. All 270 comparisons agree. Take the vector at the last
event with its full multiplicity to form the
[path columns](JOINT_TRIPLES_PATHS.md), including backtracks to the root.
All 1,452 entries across the three size orders agree.

For the [transfer amplitudes](JOINT_TRIPLES_AMPLITUDE.md) at a center
$i$, work directly with the vectors $f_i$ and $P_i f_y$ in the line
of $g_i$. A factor ten on their Gram supplies the same products as
the two scaled scalar coordinates. Sum the Grams of the individual
column differences, including padded zeros. All 534 entries agree.

The two [cycle slacks](JOINT_TRIPLES.md) and twelve
[ordinary](JOINT_TRIPLES_LISTS.md) and [outside](JOINT_TRIPLES_OUTSIDE.md)
score rows agree with direct counts over the labeled events. The
scores use no low-degree corrections on this input. These combinatorial
tests are valid even on the formal example because they only need
triangle freedom, the list sizes and the probability bounds.

## Conditional integration and uncentered determinants

[The check](review_joint_conditional.py) installs `--conditional` via
the directional checker's final assembly routine, using only the actual
records of the formal input and fixing its three counts and edge total.
Run `python3 -B -S review_joint_conditional.py`. It compares 265 available
[weighted marks](JOINT_FIVE_MARKS.md) to the direct products and checks
all fixed-count equations. No extra coordinates are needed.

For a separate derivation of the [ordered pair test](JOINT_DEFECT_PAIR.md)
put $y=f_i-2\sum_{k\in N(i)}P_k f_i$, where the sum runs over both
neighbor lists. Then $\|y\|^2=p_i$ by orthogonality of the union and
$\psi^*y=-3p_i$. Set $z=f_j^*y$. The Gram determinant of
$\psi,y,f_j$ is
$$
p_i p_j-9p_i^2 p_j-p_i p_j^2-|z|^2-6p_i p_j\operatorname{Re}z.
$$
This is nonnegative in a Hilbert space. Divide by $p_i p_j$ and
multiply by 100. All 443 profile comparisons agree exactly, even
on the formal input where the determinants may be negative.
[The exterior-square condition](JOINT_REVIEW_WEDGE.md) couples the
two ordered tests when the partners belong to the same context.
