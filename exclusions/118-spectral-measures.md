# Spectral measures conditioned on the two degrees

The degree averages need to come from **the same three projections**.
This note couples them through the frame eigenvalues and, separately,
the principal cosines of the pair opposite each event. No graph,
probability pattern or overlap interval has been fixed. The conditions
are necessary over ℝ or ℂ. A feasible moment table would still leave
the problem of realizing it by thirty events.

Use the uniformly ordered contexts and root from
[note 112](112-signed-paths.md). Here A,B,C denote **reduced**
projections on the state complement. For a root i in A let
g=g_i−√p_i ψ and let d record the degrees towards B and C in order.
Brackets include the degree indicator. Thus for every word w,

    W(d,w) = 10 [Re ⟨g,w(A,B,C)g⟩] = 10 entry(d,w) − [10p_i].

This includes the empty word. Summing W over d takes the real trace
of Aw averaged over the orderings. Summing and multiplying by three
takes the sum over all three choices of A, averaging the two orders
for each A. The words of [note 112](112-signed-paths.md) give W
through length six.

## The frame and the two signs

Write S=2(A+B+C)−3I and use the eighteen largest eigenvalues of S.
In the general test pad the reduced space by unused directions to
dimension 27, so the remaining nine eigenvalues are marked. They
are negative since tr S=−27 and S≥−3I. In dimension 19 we can omit
the padding and markings. Use a distinct class for each of

| Class | Coordinate x | Interval |
|---|---|---|
| Unmarked positive | s | [0,11/10] |
| Unmarked negative | −s | [0,3/2] |
| Marked | 3+s | [0,2] by [Theorem 3.48bb](135-joint-fourth.md) |

Assign unmarked zeros to either sign. The bounds are from
[notes 101](101-angle-all.md) and [106](106-spread.md). Keep
unweighted moments through order seven on each list. The power sums of the
positive and negative magnitudes on the first two
lists are denoted V_j and U_j, respectively. Let e be the sum of
the marked coordinates, zero in dimension 19. Then U₁=V₁+e.

For each degree keep measures on these same lists weighted by
the squared components of g times ten under the brackets. Summing
their moments of s^j over the three lists gives W(d,S^j), j≤6,
by linear expansion. Three times their sum over d on each list
gives the unweighted measure multiplied by (3+s)/2. This follows
by expanding the diagonal of A+B+C in the eigenbasis of S.

### An integrated majorization inequality

Write v,u for the first two lists of magnitudes. Both functions
below are nonnegative for y≥0, with z₊=max(0,z).

    H₊(y) = ∑(v_i−y)₊ − ∑(u_i−3y)₊ + e,
    H₋(y) = ∑(u_i−y)₊ − ∑(v_i−3y)₊.

Indeed in dimension 19 the positive list majorizes the list formed
by splitting each negative magnitude into three equal pieces and
conversely, by [Theorem 3.48a](94-dimension-spectral.md) and
[Proposition 3.48ab](117-center.md). Apply the convex function
(z−y)₊. In higher dimension enlarge the compressed projections on
the top eighteen positions as in [note 101](101-angle-all.md).
The ordered eigenvalues increase by a total of e. Hence the sum of
the increases in positive magnitudes and decreases in negative
magnitudes is e. Undoing this enlargement can decrease the first
difference by at most e and can only increase the second.

Integrate against y^j on the two intervals [0,11/10] and [0,3/2]
respectively. For j=0,…,5 this gives moments of nonnegative measures,

    (V_{j+2}−U_{j+2}/3^{j+1})/((j+1)(j+2)) + e(11/10)^{j+1}/(j+1),
    (U_{j+2}−V_{j+2}/3^{j+1})/((j+1)(j+2)).

This imposes the comparisons jointly across orders. All univariate
measures above use moment matrices on [0,b]. Through order 2k test
squares of degree k and x(b−x) times squares of degree k−1. Through
order 2k+1 test squares of degree k times x and b−x.

### The projection kernel in the frame basis

Use the bivariate measure on the three lists of positions α,β with
weights

    K(α,β) = ∑_{P=A,B,C} |(P−(A+B+C)/3)_{αβ}|².

These weights are nonnegative and symmetric. On a diagonal position
s they equal ∑ |P_{αα}|² minus (3+s)²/12. Elsewhere there is no
subtraction. The marginal at s is (9−s²)/12 by idempotence. For
i+j≤5 the moment of s_α^i s_β^j after adding back the diagonal
subtraction is

    ∑_P tr(P S^i P S^j) = 3 ∑_d W(d,S^i A S^j).

With the diagonal correction (3−s)²/12 in place of (3+s)²/12 the
same representation uses I−P in place of P. For both corrections the
matrix on list indicators times powers through degree two, one factor
per coordinate, is positive semidefinite. This is the Hilbert–Schmidt
Gram of the compressions P f(S) P or their complementary analogues
summed over the three contexts. Use coordinate projections for list
indicators if an eigenvalue is tied across lists.

On each of the six unordered rectangles also test K on squares of
bivariate quadratics multiplied by either coordinate or its distance
to the upper end of its interval. On two unmarked negative coordinates
x,y additionally use the weight (x−y)²(2−x−y) on squares of degree one.
This vanishes on the diagonal, and distinct unmarked eigenvalues
counted with multiplicity have sum at least −2 by note 101.

[sign_kernel.py](../search/degree30/sign_kernel.py) stores unweighted
moments divided by 18 times the j-th power of 2 or 3 for unmarked or
marked coordinates. The degree and bivariate moments use 10 and 27
in place of 18 with the corresponding coordinate scalings. The masses
are at most these respective bounds. The integrated comparison moments
are divided by 128, which suffices since the lists have at most eighteen
entries, e≤27 and the two integration intervals have lengths at most
3/2. Every new variable thus has magnitude at most one. In dimension
19 the code also includes twelve fifth-moment inequalities from
[Proposition 3.48ab](117-center.md), using m_j=tr S^j.

## Principal angles seen from a degree class

Put L=B+C−I and D=B−C. On the nine principal planes of B,C choose
an eigenbasis for L with eigenvalues κ and −κ. The remaining
directions have eigenvalue −1. When κ=0 the splitting may be chosen
consistently on exchanging B and C by using the sum and difference
of paired orthogonal directions. Since D²=I−L² and DL=−LD, D
exchanges the two lines in a principal plane up to a factor of
modulus √(1−κ²). It vanishes on the remaining directions.

### Measures of one variable

Let μ be the measure of the nine principal cosines, with both
signs counted only once. Its moments of orders 0,2,4,6 are respectively
9 and the averaged traces of AB, ABAB, ABABAB. Retain the odd
moments as variables. For q=μ₂−μ₁+9/4 and T=Q−39/2, impose

    q ≤ 1/4,       T−2q ≥ (7/5)(T−1/2).

In dimension 19 also impose T−2q ≥ (7/5)(1/2−T). Indeed note 106
gives these for each pair before averaging since its spread is
at most 1/√2. When the right side is negative the corresponding
inequality follows directly from q≤1/4.

For each degree d let a_d and b_d be measures on the same nine
cosines, weighted by the squared components of g in the positive
and negative principal lines. Let e_d be its mass in the remaining
directions. In dimension 19 take e_d=0. Denote moments by a_j,b_j
with d implicit. For j=0,...,6,

    a_j + (−1)^j(b_j+e_d) = 10[⟨g,L^j g⟩].

Here L^j+L^(j−1) is the sum of the two alternating words of length j
in B,C for j>0. All the measures a_d,b_d and their complements
μ−∑_d a_d, μ−∑_d b_d are nonnegative on [0,1], since summing the
squared components over the roots gives diagonal entries of A.
The measures and e_d are unchanged on reversing the ordered degree.
For each nonnegative measure retain positivity of the moment matrices
on quadratics with weight x(1−x) and on cubics with unit weight.

There is also a signed measure r_d on the same positions. In each
plane its weight is twice the real inner product of the positive
component of g with D applied to its negative component. It changes
sign under reversal. For even j=0,2,4,

    r_j = 10[⟨g,D L^j g⟩].

Keep odd moments 1 and 3. Both matrix measures

    [ 2(1−x²)a_d   r_d ]          [ 2(1−x²)b_d   r_d ]
    [ r_d         2b_d ]    and   [ r_d         2a_d ]

are positive by Cauchy in each plane. Test squares of vector quadratics
and x(1−x) times squares of vector linear polynomials. For self-reversing
degrees the signed measure is zero and these tests are redundant.

### Measures of two variables

For each sign σ=± let the list of positions of that sign use coordinate
x=|λ| for the corresponding eigenvalue λ of L. Include all extra
directions among the negative positions. In the general model pad
the reduced space to dimension 27 with unused directions, so there
are exactly nine extras, each with x=1. The dimension-19 model has
no extras. This padding does not change any root or trace moment
involving A.

Let K_{στ} be the measure on the two lists of positions with weights
|A_{ij}|² in this basis. Keep moments of total order at most five.
They are identified with their transposes. The first marginal summed
over the second sign is p_σ, where p_+=∑ a_d and
p_−=∑ (b_d+e_d δ₁). This is projection idempotence. The signed sums give

    ∑_{σ,τ} σ^j τ^k K_{στ}(x^j y^k) = tr(A L^j A L^k)

with the same averaging, so all are known from words. For the
complementary projection I−A the measure is unchanged for σ≠τ.
For σ=τ add the diagonal measure with weights μ_σ−2p_σ, where
μ_+=μ and μ_− adds one unit atom at 1 per extra direction.

For either projection and any sign pair test squares of bivariate
quadratics times x, 1−x, y or 1−y. Also the matrix indexed by
(σ,j), j=0,1,2 with entries K_{στ}(x^j y^k) is positive. Indeed it
is the Hilbert–Schmidt Gram of A 1_σ |L|^j A where 1_σ projects onto
the designated sign positions. The same proof applies to I−A.

The implementation uses [angle_measures.py](../search/degree30/angle_measures.py).
All new variables are stored divided by ten. The univariate moments
are bounded by nine, as are the signed moments by 2|uv|≤|u|²+|v|².
Each stored bivariate moment is at most tr A²=9. The complement kernels
are expressions and require no additional variables.

The check audit_angle_measures.py uses exact rational projection
triples, eight trines with either three lines of coordinates
(1,0),(0,1),(3/5,4/5) or three orthogonal lines on the residual
space. These test the moment identities including the degenerate
angle κ=0 and the extra directions. They do not model GHZ events.

## Reproduction

From the repository root run

    python -S search/degree30/audit_sign_kernel.py
    python -S search/degree30/audit_angle_measures.py
    python -S search/degree30/run_whole.py --spectra
    python -S search/degree30/run_whole.py --spectra --dimension19

The frame audit uses eight common trines and three lines, first in a
plane with inner products 0,3/5,4/5 and then in three dimensions with
inner products 0,0,3/5. The latter case has a nontrivial marked
coordinate. Both audits check every equation and matrix in their
measure constructions by exact rational arithmetic. The twelve
tangents are separate inequalities on actual GHZ traces. The final
two commands build the combined systems including all the tests of
`--products`. No numerical conclusion is assumed.
