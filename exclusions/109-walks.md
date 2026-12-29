# Following length-two paths in both orders

This is an optional strengthening of the [whole model](103-whole.md).
It keeps all degrees and all 95 low-degree templates. The new tests
apply to the same triangle-free extensions, with no symmetry assumption.
In particular integer neighbour counts cannot be replaced by real
numbers having the same average.

Run from the repository root with assertions enabled.

    python search/degree30/run_whole.py --walks
    python search/degree30/run_whole.py --walks --dimension19
    python search/degree30/run_whole.py --walks --paired --solve --normalize

Only the last command calls an optimizer. It can take hours and requires
several GB of RAM. The optional normalization divides each large Gram
block by a positive square for the numerical solve. Candidate dual factors
are converted back before checking the original integer system. No
feasibility or exclusion claim is based on the optimizer status.

[`walks.py`](../search/degree30/walks.py) applies the
[neighbourhood sums](97-global-moments.md), the following path tests,
the [weighted commutator cuts](104-angle-overlap.md) and linear bounds
from notes [105](105-overlap-range.md), [106](106-spread.md),
[107](107-pair-gap.md) [108](108-commutator-spread.md) and [110](110-joint-line.md).
In the formulas below t_i=10p_i. Degree pairs are ordered by the named
contexts. The marks include the indicator of the specified profile.
All averaging includes the permutations of context names.

## Integer balance across the two sides

Let X,Y,Z be a uniformly ordered triple of contexts. For each centre
i∈X and each neighbour y in Y or Z assign an integer c_y by the
ordered degree of y, listing the degree towards X second. Define

    z_i = ∑_{y∈N_Y(i)} c_y − ∑_{k∈N_Z(i)} c_k.

Choose the weights w_i=10p_i or w_i=10(1−9p_i). Both are
nonnegative and have mean one over i. Use [·] for the average over
context orders and i∈X. At each ordered degree d of i put

    R_d=[w_i 1_d],      M_d=[w_i z_i 1_d].

Then for every choice of the integer scores,

    [w_i z_i²]/2 ≥ ∑_{d<rev(d)} max_{k=0,1,2} ((2k+1)|M_d|−k(k+1)R_d).      (1)

Indeed (z−k)(z−k−1)≥0 for every integer z. Apply this inequality
to both signs of z_i and multiply by the weight. The pair d and
its reverse give equal lower bounds and the omitted self-reversing
degrees contribute nonnegatively. This is stronger than just
requiring a nonnegative variance.

The left side is already linear in the two-root data. Expand the
square and use context symmetry. For each ordered triple sum

* the score square times the centre weight over edges iy into Y,
* the product c_y c_j times the total weight of common X-neighbours
  over distinct ordered y,j in Y,
* minus c_y c_k times that common weight over y∈Y,k∈Z.

Average over context orders and divide by ten. This gives
respectively factors 10, 9 and −10 on the normalized tables.
The right side only needs the single-root and edge tables.

The implementation uses scores on five classes. In order they are
degree at most two towards X, degree at most two towards the other
side among the remainder, (3,3), degree towards X at least four
among the remainder, and everything else. The eight choices are
given in DIRECTIONS. All entries are between −2 and 1 or between
zero and one. The scores are fixed independently of the unknown
support. Their difference z_i has magnitude at most 18 by the total
degree bound nine. Since R_d≤1/2 for d unequal to its reverse,
each maximum in (1) is at most 45.
The exact audit uses the labelled control with its integer graph
and positive masses. No dimension or overlap assumptions enter.

### Conditional matrices

The implementation uses the following stronger version in `countmat.py`. For each centre
degree and each of the two weights retain the weighted Gram of
the scalar one and the five counts n_h on each side, where n_h
is the number of neighbours of class h. Products of counts are
nonnegative. Their row sums towards either side equal that side's
degree times the corresponding first moments. The last count on
each side can be dropped from the PSD block. A side of degree
one has a diagonal count Gram with entries equal to its first
moments. Conditioning on the centre degree makes this a local
positivity test even though the class-pair counts are only known
in aggregate.

After removing the degree indicator by summing, each product is
known from the pair profile with the specified two endpoint classes
and the central weight summed over their common cell. Include the
diagonal term on the same side and class. Each individual count
obeys the integer inequalities for k=0 up to the smaller of three
and its degree minus one. Apply the same signed inequalities as
in (1) directly to the quadratic forms of the conditional Gram.

Finally ten times the ordinary Gram equals nine times the t_i
Gram plus the 10(1−9p_i) Gram. If the second moment of t_i is
available this ordinary Gram may be extended by the column t_i
since all mixed first moments are already present. The additional
stored variables are weighted count products divided by 64,
bounded by 49/64 by the degree bound and mean-one weights.
The labelled complex control passes audit_countmat.py exactly.

## Exact projection identities by interchanging opposite pairs

Use t_i=10p_i, G_ij=⟨g_i,g_j⟩ in the phases ⟨ψ,g_i⟩=√p_i and
U^Y_il=⟨g_i,Π_Y g_l⟩. For any one of the contexts X and distinct
j,k outside X write

    V_X(j,k) = ∑_{i∈X, i∼j} √t_i G_ki.

Only neighbours common to j,k contribute. For j,k in the same context
Y this gives two quantities V_X,V_Z. For j∈Y,k∈Z it gives one V_X.

**Proposition.** With m^Y_il the number of common Y-neighbours,
including m^Y_ii=d_Y(i), one has

    ∑_{j,k∈Y, j≠k} |V_X(j,k)|²
         = ∑_{i,l∈X} m^Y_il √(t_i t_l) U^Y_il − ∑_{j∈Y} t_j,          (1)
    ∑_{j,k∈Y, j≠k} V_X(j,k)* V_Z(j,k)
         = ∑_{i∈X,l∈Z} m^Y_il √(t_i t_l) U^Y_il − ∑_{j∈Y} t_j,        (2)
    ∑_{j∈Y,k∈Z} |V_X(j,k)|²
         = ∑_{i,l∈X} m^Y_il √(t_i t_l) U^Z_il.                       (3)

*Proof.* Expand both factors. Summing over j counts the common neighbours
of i,l. Summing over k gives the projection through its context. In
(1) and (2) subtract the diagonal V_X(j,j)=V_Z(j,j)=√t_j by the state
identity. ∎

Taking real parts yields linear identities for the two-root data.
The left sides of (1) and (2) fix both signed costs
∑|V_X±V_Z|². The product in (2) vanishes when only one side has
a common neighbour. Thus the price of such pairs can be charged to
the difference of the two right sides, without estimating a fourth
power of any edge overlap.

### Grouped Gram and additional bounds

Retain the real Gram of the scalar tuple (√t_k,V_X,V_Z) on
same-context pairs and of (√t_k,V_X) on cross pairs. For example
√t_k V_X is the original pair mark for the inner product of f_k
against the state-weighted sum over X-neighbours of j, scaled by 10.
Equations (1)–(3) fix the sums of all new Gram entries. In the
symmetric ten-event model average over ordered context triples and
divide each formula by ten. The resulting factors are 9 on
same-context distinct pairs, 10 on cross pairs and 1 on single
events. The diagonal i=l on the right of (1) gives the edge energy
t_i|G_ik|² multiplied by d_Y(i), and in (3) the same energy is
multiplied by the degree towards the other outside context.

For fixed k outside X and j ranging over Y except k put
m=|N_X(k)∩N_X(j)| and d=d_X(k). Cauchy–Schwarz gives

    ∑_j |V_X(j,k)|²/m
        ≤ ∑_{i∈N_X(k)} (d_Y(i)−1_{k∈Y}) t_i |G_ki|²,
    ∑_j |√t_k−V_X(j,k)|²/(d−m)
        ≤ ∑_{i∈N_X(k)} (10−d_Y(i)) t_i |G_ki|².

A zero denominator indicates the empty cell, whose numerator is
zero as well. The second row uses the sum over private neighbours
of k. Both constraints can retain k's degree. For k outside Y
we keep its degree towards X. For k in Y we keep both degrees.
The default grouping also retains the common-neighbour counts.
The medium grouping additionally records whether each degree of j
exceeds three. Each new second moment is stored divided by ten
and has magnitude at most one by Bessel and ∑_{i∈X}t_i=10.

The audit checks the new equations, inequalities and Gram blocks
on the existing complex labelled control by rational arithmetic.
The identities require the weighted state sums but no representation
dimension or uniform distribution.

### A refinement using second projections

For j∈Y,k∈Z keep the two scalars

    V_X(j,k),  √t_j U^X_kj.

Sum their Gram over k, averaging at each ordered degree of j.
This is the Gram of Π_Z M_X(j), Π_Z Π_X √t_j g_j for

    M_X(j)=∑_{i∈X, i∼j} √t_i g_i.

The entries are available in the second-projection model. In particular
the first diagonal also equals ∑_{i∈X,i∼j}√t_i ⟨M_X(j),Π_Z g_i⟩,
using edge marks only. Sum this diagonal over the root degrees and
equate it to the right side of (3). To strengthen the local Gram,
append the vectors of entries √t_k restricted to disjoint groups
defined by the common count and k's degree towards X capped at four.
The new off-diagonal entries are exactly the original two-root Gram
marks. Both leading entries vanish on edges jk, so these edges may
be omitted. This refinement adds no variables and needs only the
second-projection model. Run audit_swapped_twice.py for an exact check.

## Coupling the fourth moment to common-neighbour counts

Write G for the Gram of unit events, a_ij=|G_ij|², q_iY=∑_{y∈Y}a_iy
and U^Y_ij=⟨g_i,Π_Y g_j⟩. The support may be any triangle-free extension.
For i,j distinct and both outside Y write m=m^Y_ij for the number of
their common neighbours in Y. Put |U|²/m=0 when m=0. The bounds below
hold over the real or complex numbers in any dimension.

**Proposition.** Choose the six ordered triples X,Y,Z of contexts. Then

    ∑_{XYZ} ∑_{i∈X,j∈Z} |U^Y_ij|²/m^Y_ij
        ≤ ∑_{XYZ} ∑_{y∈Y} q_yX q_yZ,                                    (1)
    ∑_{XYZ} ∑_{i≠j∈X} |U^Y_ij|²/m^Y_ij
        ≤ ∑_{XYZ} ∑_{y∈Y} (q_yX² − ∑_{i∈X} a_yi²).                       (2)

The right side of (1) is the same-context **diagonal** contribution to C.
Thus all transfer entries with a unique middle event must already be paid
for at full price by this diagonal contribution. These requirements
are independent of any lower estimates on the signed difference L.

*Proof.* For fixed endpoints the right-side contribution before summing is
∑_y a_iy a_yj. Cauchy applied to the m summands G_iy G_yj gives the
left side, with equality at m=0,1. For (2) subtract the contribution
from i=j. ∎

### Localized version used in wedges.py

Partition the endpoints i outside Y by any function of their ordered
degree pair, listing the degree towards Y first. For y∈Y put

    b_X(h) = ∑_{i∈X, class h} a_yi,

and similarly b_Z(k). Restrict (1) to endpoint classes h,k by replacing
q_yX q_yZ by b_X(h)b_Z(k). Restrict (2) using b_X(h)b_X(k) with
subtraction of the fourth powers on class h only when h=k. The
inequalities are exact equalities whenever the applicable profiles
have at most one common neighbour. In the symmetric ten-event model,
average each side over the ordered triples and divide by ten. This
means multiplying the normalized two-root profile terms by 10 in (1)
and by 9 in (2), and averaging the right side at a uniform root y.

At each ordered centre degree keep the averaged Gram of the scalars

    1, 10 p_y, all b_X(h), all b_Z(k).

The first two rows are given by existing edge frequencies, masses,
energies, unweighted squares and root second moments. Summing the
new product variables over both classes recovers respectively the
diagonal squares and mixed products of the coupled fourth-moment model.
All product variables are nonnegative and each row sum over both sets
of classes is at most the corresponding first moment, since
q_yX+q_yZ≤1 by triangle freedom. Each class square dominates its own
sum of edge fourth powers.

At an edge iy keep the Gram of 1, 10p_i, 10p_y, a_iy. Its new diagonal
moments are E[(10p_i)²], E[(10p_y)²] and E[a_iy²], all with the edge
profile indicator included. Summing the first over all neighbour degrees
and multiplying by ten recovers the first endpoint's second moment
times its degree towards Y. The second follows by endpoint reversal.
Each probability second moment is stored divided by two and is bounded
by 10/9 times the corresponding first moment before storage. Also
a_iy²≤a_iy. All new variables thus have magnitude at most one.

The five default endpoint classes distinguish degree at most two
towards the centre, degree at most two on the other side among the
remainder, (3,3), the other degrees starting with three, and everything
else. The audit evaluates the new blocks and linear constraints with
rational arithmetic on the labelled complex control, scaling the
off-diagonal overlaps by 1/10 to guarantee q_yX+q_yZ≤1. Only the
wedge constraints are tested on this control.

## State-weighted covariance on paths of length two

Use t_i=10p_i and r_yi=√(t_y t_i)G_yi with G the Gram of unit
events in the state phases. Write i∈X and y∈Y. For k∈Z choose either
Z=Y (including y=k) or the remaining context. At a centre i put
a=d_Y(i), b=d_Z(i), and

    z_iY=∑_{y∈Y} t_y |G_yi|²,          B_iY=t_i z_iY=∑_{y∈Y}|r_yi|².

The identity ∑_{y∈Y} r_yi=t_i and Cauchy give z_iY≥t_i/a. Thus
for any valid upper bound c on t_i,

    0 ≤ a B_iY − t_i² ≤ c(a z_iY − t_i).                               (1)

Both inequalities are linear after conditioning on i's ordered degree.
The two sides of an edge use the same |r_yi|², whose expectation
dominates the square of the mean of Re r_yi. Also |r_yi|²≤c t_y|G_yi|².

For every occurrence of a path y,i,k use the two scalars r_yi+r_ki
and t_i. Sum their real outer products over paths. For fixed i the
result is

    [ b B_iY + a B_iZ + 2t_i²    (a+b)t_i² ]
    [ (a+b)t_i²                  a b t_i²  ].                         (2)

Indeed the mixed product of the edge marks, summed over y,k, is
exactly t_i². No sign assumption or uniformity enters this identity.
The difference r_yi−r_ki instead gives b B_iY + a B_iZ − 2t_i².
When Y=Z the diagonal y=k is included and contributes to the sum
and to the second moment of t_i, but its difference vanishes.

Now group by the two endpoint degrees capped at four and the
common count m in X. On every group of endpoint pairs the mass
of the paths is the sum of m. The two first moments needed for (2)
are the marks of the endpoints against their common cell, added
together, and the total mass in the common cell. The diagonal y=k
uses the edge marks directly. Adjoin the constant one to each
group's Gram and require that the sum of its lower 2-by-2 blocks
is dominated by the sum of (2). For symmetric averaging the
b B_iY and a B_iZ terms contribute equally, as do the a t_i² and
b t_i² terms. The difference test in the implementation only uses
Y=Z and groups with distinct endpoint classes. Orient the endpoints
by class before taking differences.

All sums are averaged over context orders and divided by ten. The
new edge squares are stored divided by two. Group second moments
are stored divided by 100. Indeed the total t_i² entry in (2) is
at most 49·10/9 after averaging and the other diagonal is at most
16·10/9, using ∑_y |G_yi|²≤1, t_y≤10/9 and the side-degree cap
seven. Each individual entry has magnitude at most one after storage.

The rational audit uses the labelled complex control, with the
universal cap 10/9 and without assuming that this control satisfies
the stronger physical caps or the projection bounds.

## Limiting the negative contribution of four-cycles

Write G for the unit-vector overlap matrix from A to B, with
G_{ib}=⟨g_i,g_b⟩ in the state phases. For i≠j in A restrict its two
rows to the common B-neighbours. Write x,y for those rows, m for
their length, and

    Y = |⟨x,y⟩|²,      Z = ∑_b |x_b y_b|².

Let s be the vector of square roots of the B probabilities on this
common set. Let V_i be the squared distance of x from the complex
span of s. Define V_j using y, and set both equal to zero when m=0.
Edges with zero overlaps are allowed. The following holds in every
dimension, with no restriction on the two degrees.

    2(Z−Y) ≤ ‖x‖² ‖y‖²−Y ≤ λ (V_i+V_j),             (1)

where λ=1 always works. If κ is the largest principal cosine of the
**reduced** pair we can instead use λ=κ²+(1−κ²)(p_i+p_j). In
particular λ=95/144 suffices if κ=3/4, using p_i+p_j≤2/9.

*Proof.* The first slack is ∑_{b<c}|x_b y_c+x_c y_b|² by direct
expansion. The middle term is the determinant of the two-row Gram.
Its largest eigenvalue is at most λ by compressing Π_B to the two
A events and then discarding columns. The state part of the full
compression has rank one with trace p_i+p_j. For the smaller eigenvalue
take any unit linear combination of x,y annihilating the s component.
Its squared norm is at most V_i+V_j by Cauchy. ∎

For m=0 or 1 there is no cancellation and all three terms vanish.
For m≥2, Z−Y is minus twice the real sum of the oriented four-cycle
products. Thus (1) controls potential *negative* interference using
a quantity visible in the two-root data.

### Bound on C+L

For this pair put q_i=∑_b |G_{ib}|², q'_b=∑_i |G_{ib}|² and
F₄=∑_{i,b}|G_{ib}|⁴. Then

    tr (G G†)² ≥ ∑ q_i² + ∑ (q'_b)² − F₄ − λ ∑_{i≠j} V_i.      (2)

Indeed the left side equals ∑ q_i²+∑_{i≠j}Y, and the sum of Z
over these ordered pairs is ∑ (q'_b)²−F₄. By note 102 the sum of
the left sides over the six ordered sides is C+L. More strongly,
sum (1) separately for each pair of endpoint degree classes, using
the grouped sums of Z already present in the wedge calculation.
It is essential to retain the class pair here since positive and
negative cycle sums in different classes need not balance locally.

### Linear tests without auxiliary variables

On the common set above let M=10‖s‖², E_i=t_i‖x‖²,
h_i=√(10t_i) Re ⟨x,s⟩ and similarly for j. Use l=5/66 as a
lower bound on t_i by [Theorem 3.94a](19-small-probabilities.md).
In the whole model the coefficient λ is one.

There is an especially short direct bound for m≥2. The smaller
eigenvalue of the two-row Gram is at most either Rayleigh quotient
with coefficients (√t_i,±√t_j). Since t_i+t_j≥10/9 by the deficit
budget, this gives

    2(Z−Y) ≤ (9λ/10) (E_i+E_j ± 2√(t_i t_j) Re⟨x,y⟩).          (3)

For m≤1 the left side vanishes, so use zero there. Also, for any
positive integer k, testing the approximation √(10)s/k to √t_i x
gives

    l V_i ≤ E_i − 2h_i/k + M/k².

Substitute these bounds on both V terms in (1). The code
fastcancel.py sums (3) and these latter tests with k=3,4,5 by
unordered pair of endpoint classes. It introduces no unknowns.
The sum of Z for an ordered class pair a,b equals the sum over B
events of the products of the two corresponding grouped squared
overlap sums. For a=b subtract the edge fourth powers to remove
coincident endpoints. In units averaging over the first event
the left side uses twice this product sum less 18 times the
two-root Y average, since a distinct partner has nine choices.
The right side of (3) uses nine times the two-root quantities.

## Exact controls

    python search/degree30/audit_countmat.py
    python search/degree30/audit_swapped.py
    python search/degree30/audit_swapped_twice.py
    python search/degree30/audit_wedges.py
    python search/degree30/audit_pathcov.py
    python search/degree30/audit_fastcancel.py

The swapped and covariance tests use the labelled complex fixture.
The wedge and cancellation tests rescale its off-diagonal entries by
1/10 and 1/100 respectively, to give the contractions needed for
those particular inequalities. The test data do not constitute a
quantum realization. The solver uses the cross-context version of
the covariance test and the medium grouping of the swapped moments.
