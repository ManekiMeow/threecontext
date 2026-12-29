# A uniform gap at both ends of every pair spectrum

**Theorem 3.48ai.** In any positive (10,10,10) realization, real or complex
and in any dimension, **every** principal cosine κ of **each** pair of
reduced context projections satisfies

    1/100000 < κ < 1249/1250.

In particular each full pair overlap matrix has smallest singular
value greater than 1/100000. The lower gap will follow from a
weighted count of missing partners. It avoids classifying the tails
of an eight-trine arrangement. The upper gap follows separately
from the two costs on a pair in [note 107](107-pair-gap.md).

Use A,B,C for reduced projections, Ψ for the state projection and
Π_A=A+Ψ etc. for full projections. For a unit event vector g_i let
p_i be its state probability, δ_i=1−9p_i. We use 1/132<p_i≤1/9
from [note 19](19-small-probabilities.md) and Lemma 1.1. The ten
deficits in any context sum to one. Use the actual support or any
triangle-free extension. All finite decimals in the proof are rational.

## A weighted count for any ordered pair

**Lemma 3.48aj.** For X,Y two contexts write m_i for the total
probability of neighbours of i on the other side, in either direction.
Define t_i=(m_i−1/3)₊ and

    b_X² = ∑_{i∈X} p_i t_i²,          b_Y² = ∑_{i∈Y} p_i t_i².

Let I consist of X-rows of degree at most three towards Y and put
n=|I|, r=∑_{i∈I} p_i. In the event basis of X let
D=4XYX−X, where X,Y denote the reduced projections. Then

    1−r ≤ 1/3 + 11.5 b_Y + 9√(1−r) b_X,                           (1)
    ‖offdiag D‖²_F ≥ 9 (2∑_{i∈I} p_i² − 5 b_Y − 132 b_Y²).         (2)

In particular if b_X≤.0045 and b_Y≤.0018, then ‖offdiag D‖²_F>1.05.

For (1), an X-row of degree d≥4 sees deficit d−9m_i≥1−9t_i.
Multiply by its probability, sum and reverse the incidences. With
η=1−r this yields

    η−9√η b_X ≤ ∑_{y∈Y} δ_y m_y ≤ 1/3+√132 b_Y,

since ∑δ_y²/p_y≤132. For i in I let P_i be the total probability of
other X-events sharing no Y-neighbour with i. Counting the union
of the reverse lists, which all contain i, gives

    P_i ≥ 1−p_i−∑_{y~i}(m_y−p_i) ≥ 2p_i−∑_{y~i} t_y.

For every such missing partner j, the ji entry of D is −3√(p_i p_j)
in state-positive phases. Thus the squared norm off the diagonal
is at least 9∑_{i∈I} p_i P_i. The error in this last sum before
multiplication by nine is bounded by

    ∑_{y∈Y} m_y t_y ≤ (1/3)∑ t_y + ∑ t_y² ≤ 5 b_Y + 132 b_Y².

Indeed ∑1/p_y≤225 by convexity, with the maximum on the closed
capped simplex at eight probabilities 1/9, one 1/132 and the remainder.

For the numerical consequence, (1) gives η<.38 by substitution
at .38 and monotonicity of η−.0405√η above it. Hence n≥6.
For n=6 use r>.62. For n≥7 use r≥(n−1)/9, since each of the
other 10−n probabilities is at most 1/9. In both cases
∑_{i∈I}p_i²≥r²/n≥4/63. Now apply (2). ∎

## From triangle freedom to the excess masses

For i in X and the third context Z put g=(I−Ψ)g_i and

    h_i = ‖YZg‖²−p_i/2 = Re ⟨YZg, Zg+g/2⟩.

Here Re ⟨g,YZg⟩=−p_i since the two full projections of g_i are
orthogonal by triangle freedom. The vector Π_Y Π_Z g_i has state
coefficient √p_i and is supported outside the Y-neighbours of i.
Therefore p_i≤(1−m_i)(3p_i/2+h_i), giving

    t_i ≤ 4(h_i)₊/(9p_i),        b_X ≤ (4/9) ‖(h_i/√p_i)_{i∈X}‖₂.  (3)

Indeed when t_i>0 the right side before rearrangement uses
1−m_i=2/3−t_i. We will apply (3) in both directions to the same pair.

## Suppose a principal cosine is small

Take the pair B,C with smallest cosine λ≤1/100000, and put
w=√λ≤.00317. In principal bases write its cosines as k₀=λ and
k_j=1/2+x_j for 1≤j≤8. For each principal plane choose unit principal
vectors in B and C respectively as

    u_j=c_j l_j+s_j m_j,       v_j=c_j l_j−s_j m_j,
    c_j²=(1+k_j)/2,            s_j²=(1−k_j)/2.

Here l_j,m_j are orthonormal, and planes for different j are orthogonal.
The [slack identity](13-pair-reduction.md) (Theorem 3.53) implies

    ∑_{j=1}^8 x_j² + ∑_{j=0}^8 [k_j(1−k_j) ‖(I−A)m_j‖²
                         + k_j(1+k_j) ‖A l_j‖²] = λ(1−λ).          (4)

One can first deduce ∑x_j²≤λ(1−λ) from the general form allowing
an intersection. Hence no k_j equals one and these bases exist.
A zero smallest cosine works as written. Let M,R project onto the eight
m_j and the eight l_j respectively with j≥1. Put T=I−M−R on the
state complement, allowing extra dimensions. From (4),

    ‖(I−A)M‖_F ≤ 2.01 w,      ‖A R‖_F ≤ 1.17 w,
    tr A T ≤ 1+4.05λ.                                              (5)

Indeed on these eight indices .4968≤k_j≤.5032, k_j s_j²≥.12499
using x_j²≤λ, and tr A=9. Exchange B and C if necessary so that
a=‖A u₀‖²≤(1+λ)(1+4.05λ)/2. This uses
u₀u₀†+v₀v₀†≼(1+λ)T. We will use (1)–(3) with X=B and Y=A.

### From A towards B

For an A-event write α_j,β_j for the coordinates of g on l_j,m_j.
Use α,β for their respective lists with j≥1. Then

    p_i = ∑_{j=0}^8 k_j(s_j² |β_j|²−c_j² |α_j|²).

In particular .12499‖β‖²≤p_i+.379‖α‖²+.501λ, so
‖β‖≤2.85√p_i by (5) and p_i>1/132. The j-th contribution to
h_i=‖BCg‖²−p_i/2 is

    k_j(k_j−1/2)s_j² |β_j|² + k_j(k_j+1/2)c_j² |α_j|²
                          − 2 k_j² s_j c_j Re(ᾱ_j β_j).

At j=0 its absolute value is at most .251λ(|α₀|²+|β₀|²), using
‖BC‖²=λ² on that plane and the two eigenvalues of (BC+CB)/4.
On the eight other indices the three coefficients in absolute value
are at most .125|x_j|, .38, .222 respectively. Consequently

    ‖(h_i/√p_i)‖₂ ≤ .125·2.85w + .38·11.5·(1.17w)²
                    + .222·2.85·1.17w + .251·11.5·2λ.

Indeed the lists over events i of ‖(x_j β_j)‖ and ‖α‖ have Euclidean
norms at most w and 1.17w by (4) and (5). For squared terms use
1/√p_i≤11.5 and bound their Euclidean norm by their sum. Thus
b_A≤.0018 by (3).

### From B towards A

For a B-event write g=∑ z_j u_j and let z be the list with j≥1.
Set f=Cg=∑ k_j z_j v_j and d=f+g/2. Then

    ‖M f‖≤.253‖z‖,       ‖R f‖≤.438‖z‖,          ‖T f‖≤λ |z₀|,
    ‖M d‖≤.502‖(x_j z_j)‖,     ‖R d‖≤.872‖z‖,   ‖T d‖≤.501 |z₀|.

Thus ‖d‖≤.88, ‖A d‖≤.51 by (5), and
‖(A−M) f‖≤1.03 w ‖z‖+λ. Since p_i=−Re ⟨g,A f⟩, replacing A
by M gives .12499‖z‖²≤p_i+1.03w‖z‖+λ. This implies ‖z‖≤3.1√p_i
by p_i>1/132.

Compute h_i=Re ⟨A f,d⟩ by splitting f into M,R,T components.
For the first two terms use the vectors M A d and R A d. The
map g↦d on B has operator norm at most .88 and g↦A d has norm at
most .51 by the same component bounds on every unit g in B.
By ∑_{i∈B} gg†=B, summing squared image norms over events therefore
gives

    (∑ ‖M A d‖²)^(1/2) ≤ (∑ ‖M d‖²)^(1/2) + (∑ ‖M(I−A)d‖²)^(1/2)
                         ≤ .502w + ‖M(I−A)‖_F · .88,
    (∑ ‖R A d‖²)^(1/2) ≤ ‖R A‖_F · .51.

Here R A d=R A(A d) uses idempotence. The T term costs at most
λ |z₀| ‖A d‖ pointwise and ∑ |z₀|²=1. We obtain

    ‖(h_i/√p_i)‖₂ ≤ .253·3.1(.502+2.01·.88) w
                         + .438·3.1·1.17·.51 w + .51·11.5λ.

This gives b_B≤.0045 by (3).

### Contradiction on the off-diagonal entries

Let U have columns u_j, j≥1, and W have columns s_j m_j for
the same indices. Then ‖W‖≤.502 in operator norm and

    ‖A U−W‖_F ≤ (.502·2.01+.868·1.17)w ≤ 2.03 w.

In this basis the compression of A to B has eight by eight block
(AU)†(AU). Its Frobenius distance from I/4 is at most
(1+.502)·2.03w+w/2 by comparison with W†W. The off-block column
has norm at most 2.03w because W†u₀=0. Thus D=4BAB−B differs
from (4a−1) u₀u₀† in Frobenius norm by at most 19w. In the B-event
basis, ‖offdiag(u₀u₀†)‖²_F≤9/10 by Cauchy on the ten squared
coordinates. Hence

    ‖offdiag D‖_F ≤ (1+11λ)√(9/10)+19w < √1.05,

contradicting Lemma 3.48aj. This proves the lower gap.

## The upper gap

Let the largest cosine of B,C be μ=1−η with η≤1/1250. A common
reduced direction is already excluded by
[Corollary 3.56(3)](13-pair-reduction.md). Write k_j for the nine cosines and a_j,b_j
for ‖A l_j‖², ‖(I−A)m_j‖². Set E=A+B+C−3I/2 and
v=∑_{k_j other than the chosen μ}(k_j−1/2)². By (4) with μ
as the distinguished value,

    v + ∑ k_j(1+k_j) a_j ≤ μη.

Every cosine is therefore at least .47. The sum of the two squared
pair costs with A is

    ‖B E A‖²_F + ‖C E A‖²_F = tr A(B+C)(B+C−I/2)²
       = ∑ [(1+k_j)(1/2+k_j)² a_j + (1−k_j)(1/2−k_j)² (1−b_j)].

Indeed E A=(B+C−I/2)A. On [.47,1] we have (1/2+k)²/k≤9/4.
The sum is thus at most (9/4)(μη−v)+v+η/4≤5η/2.
But each of the two terms is strictly greater than 1/1000 by
[Theorem 3.48o](107-pair-gap.md). This rules out η≤1/1250. ∎

## A quantitative two-step transfer test

**Corollary 3.48ak.** Let the span have dimension 19+q. For three
different contexts X,Y,Z write V_X for the matrix of event columns
and Y_XY=V_X†V_Y. Form the matrix from
[Proposition 3.100](13-pair-reduction.md),

    Ξ = Y_XY − Y_XZ Y_ZY = V_X†(I−Π_Z)V_Y.

At least 9−q singular values of Ξ are greater than **1/30**.
In dimension 19 every 9-by-9 submatrix has smallest singular
value greater than 1/3960. The entries are direct overlaps on edges and negative sums over
two-step paths through Z elsewhere. Both conclusions work without
assuming maximality or equality of probabilities.

To prove the singular value bound, first take the two largest cosines
of the X,Z and Y,Z pairs, one from each, labelled μ≥ν. We claim

    (1−μ²)(1−ν²) > 1/900.                                        (6)

If μ≤.98 this follows by substitution. Otherwise put η=1−μ<.02.
The upper-gap estimate with μ still gives a sum at most 5η/2,
since every other cosine of that pair is at least 1/2−√.02>1/4,
which suffices for (k+1/2)²/k≤9/4. The two costs include the
one for the pair with cosine ν. That cost is at least (ν−1/2)₊².
Indeed for its unit principal vectors a,b and the remaining reduced
projection P,

    Re ⟨a,E b⟩ = ν/2 + Re ⟨a,P b⟩ ≥ ν/2 − ‖a−b‖²/4 = ν−1/2.

This uses the difference of the two squared norms ‖P(a±b)‖².
The other cost exceeds 1/1000, so ν<1/2+√(5η/2−1/1000).
Over the three intervals for η with endpoints 1/1250, .001,
.002, .02 we get upper bounds .539, .571, .724 for ν respectively.
Substituting the smaller η and the upper bound on ν in each
interval proves (6).

Remove the state directions from the two coefficient spaces.
The maps (I−Π_Z)V_X and (I−Π_Z)V_Y there have dimension-nine
ranges inside the same (9+q)-space and smallest singular values
√(1−μ²),√(1−ν²) in some order. Their ranges intersect in dimension
at least 9−q. On the inverse image under the second map of this
intersection, the product with the adjoint of the first has lower
norm bound given by the product of those two singular values.
This proves the claim by (6) and the min-max principle.

More generally restrict to r,s≤9. Projecting the r coordinate
vectors onto the state complement of the X coefficient space
gives a map with smallest singular value √p_X(outside), since
its Gram is the identity minus the rank-one matrix of the retained
state amplitudes. Use p_Y(outside) similarly on the columns.
The same intersection argument now gives at least r+s−9−q
singular values greater than

    √(p_X(outside) p_Y(outside)) / 30.

For q=0 and r+s≥10, each outside probability exceeds 1/132.
In particular every 9-by-9 submatrix has smallest singular value
greater than 1/3960. ∎

## A signed threshold for the two-step transfer in every dimension

**Theorem 3.48al.** Use Ξ as above with state-positive phases.
In (10,10,10) over ℝ or ℂ **in every dimension**, every nonempty
r by s submatrix with r+s≥10 contains at least one of

    Re Ξ_ij > 1/35   on a direct edge,    Re Ξ_ij < −1/35   on a nonedge.

If r,s≥2 the threshold improves to 1/23. This holds in any triangle-free
extension. The support at the stated signed 1/35 threshold therefore
retains a perfect matching after deleting any one row and one column,
by Hall's theorem. For ten-event contexts X,Y and an unrestricted third
context Z, the same statement holds with 1/85 in place of 1/35 and
unchanged 1/23.

Indeed fix an X-event g_i and write s_i=√p_i. Put

    v=Π_Y g_i+2Π_Y Π_Z g_i=Π_Y(2Π_Y+2Π_Z−I)g_i.

By triangle freedom the bracket sends g_i to a unit vector, so
‖v‖≤1. Its state coefficient is 3s_i. In the Y basis the real part
of the j-th coefficient of v equals Re Ξ_ij on edges and −2 Re Ξ_ij
on nonedges. Moreover their respective weighted sums against the s_j
are s_i and 2s_i, separately, since the two terms defining v have
disjoint supports.

Trim the block to r+s=10 and transpose if necessary so that r≤s.
If both initial sides have at least two positions, keep both at least
two. If r=1, the nine columns include either all neighbours or all
non-neighbours. Their separate sums show that some entry has the
desired sign with magnitude at least s_i/3, since the nine s_j
sum to at most three. Apply [Theorem 3.94a](19-small-probabilities.md),
which gives p_i>1/132 in (10,10,10) and p_i>1/800 for arbitrary Z.

For 2≤r≤5 suppose the claimed 1/23 threshold fails throughout the block.
Bounding the state coefficient of v on the r omitted columns by Cauchy
and on the s retained columns by their entries gives, for every retained i,

    3s_i ≤ √r/3 + 2s/(3·23).

The r retained probabilities sum to at least (r−1)/9 by the probability
cap on the others. Consequently

    9(r−1) ≤ r(√r+2(10−r)/23)²,

false at r=2,3,4,5 by using respectively 1.415, 1.733, 2, 2.237 as
upper bounds for √r. ∎

Run `python -S search/degree30/check_cosine_gap.py` from the repository
root for exact checks of the scalar comparisons.
