# The case of vanishing compressed commutators

**Theorem 3.48bj.** Use the notation of [note 102](102-coupled-angles.md)
and [note 112](112-signed-paths.md). Assume a positive (10,10,10)
realization. Let R=0, meaning that all three compressed products
A B C A (one ordering for each outer context) are Hermitian. Here and
below "real" for projections means simultaneously real in some orthonormal
basis. This need not make the distinguished event coordinates real.

In span 19 the projections are real and their reduced parts split into
orthogonal common reducing blocks of dimension two or four. On a
two-dimensional block each projection has rank one. On an irreducible
four-dimensional block each has rank two. Write x=Q−20. Then

    0 ≤ x ≤ 5/2 − 3·2^(−1/3) < 3/25.

Equality x=0 on the left holds exactly when only two-dimensional blocks
occur, equivalently there is a simultaneous choice of principal vectors
for all three pairs. A simple spectrum of any one reduced cyclic product
is sufficient for this alignment, since a four-dimensional block would
give a repeated eigenvalue. In particular these conclusions do not follow
by assuming a common singular basis without proof.

## Common spectral subspaces in every dimension

Remove the state. Let X,Y,Z be the 9 by 9 overlap matrices from B to A,
C to B and A to C respectively. Then M_A=XYZ, M_B=YZX and M_C=ZXY.
Put S=2E, H_A=A S² A on the reduced A space. Then H_A=I+8M_A, H_A≥0
and tr H_A=1. Each kernel vector v of H_A obeys Sv=0 and Bv+Cv=v/2.
Hence BCv=−Bv/2, CBv=−Cv/2 and A Bv=A Cv=v/4 by Hermiticity. Thus v
and Bv span a reducing trine plane. Planes from orthogonal v are
orthogonal since ⟨Bv,Bw⟩=⟨v,w⟩/4. [Theorem 3.48ai](123-cosine-gap.md)
gives invertibility of X,Y,Z. Thus H_A cannot have eigenvalue one.
Since tr H_A=1, it has rank at least two and M_A has spectrum in
[−1/8,0). This argument only
needs M_A Hermitian at this stage.

Now M_A X=X M_B and the cyclic identities, including the adjoints, give
orthogonal reducing subspaces of the three projections labelled by a
common eigenvalue −μ, 0<μ≤1/8. Indeed the overlap between any two
eigenvectors with different labels vanishes. On each label space the
three context dimensions are equal, say r. Put δ=1−8μ. Then

    ∑ r=9,    ∑ rδ=1,   ∑ rμ=1.

Here and below sums run over blocks. No pair has a nonzero reduced
intersection, since on an intersection of A and B the quadratic form
of ABC A is that of C and thus nonnegative. Every label space spans at
least 2r dimensions. Equality holds for every label in span 19.

## A matrix quadratic

Fix a label. Set P=X X†, L=Z† Z and use the Gram of the three context
bases. Take the Schur complement of its A diagonal and conjugate the
remaining two rows by X,Z†. The resulting positive matrix is

    [ P−P²         −μI−PL ]
    [ −μI−LP        L−L²  ].

Since 0<P<I, the second Schur complement gives

    L−μ² P^(-1) ≥ (L+μI)(I−P)^(-1)(L+μI).

With V=(I−P)^(-1/2)(L+μI)(I−P)^(-1/2) this becomes

    V−V² ≥ f(P),      f(p)=μ(p+μ)/(p(1−p)).                     (1)

Equality holds precisely in span 2r for this label. In every dimension
f(p)≤1/4 yields 2μ≤κ(1−κ) for every singular value κ=√p of X.
This holds for all three pairs. In particular (2√P−I)²≤H_A on
the full reduced space.

## The equality classification in span 19

In (1) equality makes V commute with f(P). Restrict further to a
common reducing summand where f(P)=dI. This reduction passes to all
three context bases, since one can choose X=√P and Z=√L by independent
basis changes and then Y=−μ X^(-1) Z^(-1). Now P and V each have at
most two eigenvalues, by their quadratic equations. Thus they are affine
functions of two orthogonal projections. The elementary two-projection
decomposition gives common reducing pieces of size one or two, real in
an appropriate orthonormal basis. This makes X,Y,Z real there. The Gram
itself is real and the corresponding span has twice the piece size.

On a size-one piece the determinant of the three-line Gram is zero,
so the three squared cosines p,q,r satisfy

    p+q+r=1−2μ,          pqr=μ².

On an irreducible size-two piece let p,q be the distinct eigenvalues
of P, and let T=Y Y†. Define

    u=1−tr P,     v=1−tr L,     w=1−tr T.

Then u=μ/d>0, pq=μu, since f(p)=f(q)=d. The eigenvalues of V have sum
one and product d. In the P eigenbasis write t=V_11, so

    v=2μ+pt+q(1−t),
    det L=det(L+μI)−μ tr L−μ²=μv,
    tr(PL)=uv−μ.

The last line follows by expanding L and using p(1−p)=u(p+μ)
and the analogous formula for q. Since T is unitarily represented by
μ² P^(-1/2)L^(-1)P^(-1/2) on this piece, taking the two-by-two
inverse gives

    tr T=1−μ/(uv),      uvw=μ,      det T=μw.

The value t lies strictly between the two eigenvalues of V. At the two
endpoints P and V commute, so the two size-one formulas give
u+v+w=1+4μ at both endpoints. The function v+μ/(uv) is strictly
convex in v. Thus on an irreducible size-two piece

    Δ=1+4μ−u−v−w > 0,
    Δ ≤ 1+4μ−3μ^(1/3).

Set Δ=0 on size-one pieces. The sum of the three squared pair
overlaps on each piece is now r(1−2μ)+Δ, r=1,2. Restoring the state
and using ordered pairs gives Q=20+2∑Δ. On a size-two piece δ≤1/2
and 2Δ≤g(δ)=3−δ−3(1−δ)^(1/3). The function g is convex with g(0)=0
and ∑_{r=2}δ≤1/2. This gives the stated upper bound.

## Consequences for the existing moment program

In this subsection only, use X for the scalar fifth moment, C for the squared-transfer
sum, and Y for ∑‖H_A‖²_F, as in notes 102, 104 and 112. Put

    W=Y/3=∑ rδ²,    N=160X−16(D+2C)+8Q−207.

In span 19 and with R=0, the following are linear cuts.

    x ≤ 71+W−32X ≤ 2x,              16x ≤ N−Y ≤ 18x,
    D ≤ 11/8 − (9/2)x.                                              (2)

For the first two, the exact identities are

    32X=71+W−32∑ μΔ,
    16(D+2C)=308+2W−16∑ (1+12μ−2Δ)Δ,
    N−Y=32∑ (1+μ−Δ)Δ.

Indeed the reduced contribution to X from each piece is −μ times the
sum of the three squared pair overlaps, by cycling a trace of length five.
The state contributes 3. Also ∑ rμ²=(7+W)/64. For size one the
contributions to D,C respectively are

    11/8−6μ+8μ²−4(pq+qr+rp),     2(pq+qr+rp).

For size two put s=u+v+w and z=uv+vw+wu. They are

    15/4−(3+4μ)s+2s²−4z,         2(z−3μ).

For C use tr(PL)=uv−μ and the two cyclic versions, or directly
multiply the two overlap matrices through the specified context.
The state adds six to C. Substitution gives the stated formulas.
When Δ>0 we have 1/16≤μ≤1/8 and Δ<3/50, giving (2) for X and N.

For D on size one use pq+qr+rp≥μ√(3(p+q+r))≥3μ/2. This gives
D_piece≤(11/8)δ. On size two use z≥3μ^(2/3), and s=1+4μ−Δ to get

    D_piece ≤ f₀(δ) − (2s+4μ−1)Δ,
    f₀(δ) = 11/4 + (1−δ)²/4 − 3(1−δ)^(2/3).

Here 2s+4μ−1≥6μ^(1/3)+4μ−1>8/5. Both f₀ and g are convex and
vanish at zero, so their values at 1/2 give f₀(δ)≤(37/20)δ and
Δ≤(3/25)δ. For instance 2^(−1/3)>7937/10000 verifies all the
comparisons. Thus (11/4)δ−D_piece≥(9/10)δ+(8/5)Δ≥9Δ.
Summing gives the last bound of (2).

## Two Hermitian compressions suffice for the lower bound

**Theorem 3.48bk.** Return to the overlap matrices X,Y,Z. Assume only M_A and M_B
Hermitian, in span 19. Then Q≥20, with equality precisely under
simultaneous principal alignment. In particular at Q=20 the third
product is automatically Hermitian.

Write T=−M_A>0 with tr T=1. As before all three overlaps are invertible,
and P=X X† commutes with T since M_A X=X M_B and both M's are
Hermitian. Set L=Z† Z and choose coordinates making X=√P and Z=√L.
Then Y=−X^(-1) T Z^(-1). The same two Schur complements give

    L−T P^(-1) T = (L+T)(I−P)^(-1)(L+T).

Indeed this equality holds even without assuming M_B Hermitian.
Put

    V=(I−P)^(-1/2)(L+T)(I−P)^(-1/2),
    J=(I−P)^(-1/2) T (I−P)^(-1/2),    K=J(P^(-1)−I)J.

Then V−V²=J+K and V−J=V²+K. Since P,T commute, J,K commute.
Reduce further to a subspace where J+K=dI, writing r for the size.
Here P=J²/(J²+K) and T=JK/(J²+K). Put

    Δ=tr(P+L+YY†−I+2T).

Then Q−20=2∑Δ. By cyclicity and the formula for Y,

    Δ=tr K(V²+K)^(-1) − tr K(J²+K)^(-1)(I−V−J).

Write V=aI+(b−a)B with B an orthogonal projection, a+b=1, ab=d
and a≤b. Thus J²+K=(aI−J)(bI−J) and aI−J=a²I+K,
bI−J=b²I+K. The second trace becomes

    tr[(I−B)K(a²I+K)^(-1) + B K(b²I+K)^(-1)].

If a=b both terms defining Δ agree. Otherwise put t=b²−a²>0,
F=(a²I+K)^(-1) and choose an orthonormal eigenbasis h of B F B on
the range of B. Write m_h=⟨h,Fh⟩. The finite-rank inverse formula gives

    (V²+K)^(-1)=F−t∑_h F h h† F/(1+t m_h).

Consequently with g(F)=K/((a²I+K)(b²I+K)),

    Δ=−t²∑_h (⟨h,Fg(F)h⟩−m_h ⟨h,g(F)h⟩)/(1+t m_h) ≥ 0.

Indeed k/((a²+k)(b²+k)) is strictly increasing on 0<k<ab, and
K=dI−J has spectrum in this interval. Hence g is strictly decreasing
as a function of F. The covariance of a variable and a decreasing
function of it is nonpositive under each spectral probability at h.
Equality requires every h used to be an eigenvector of F. This is
equivalent to [B,F]=0, so V commutes with J,K. Thus P,T,L commute,
and diagonalization gives alignment as claimed.

## An upper bound when the span may exceed 19

**Proposition 3.48bl.** Assume R=0 and use the common spectral spaces above.
In every dimension

    Q ≤ 20+3−2√2 < 20.172.

If the reduced cyclic product has no eigenvalue of multiplicity
exactly two then Q≤20+5−2√6<20.102. If its spectrum is simple then
Q≤20. Thus Q>20 requires a repeated mode, independently of dimension.

Fix a spectral space with label −μ and common rank r. Use P,L as in
the matrix quadratic proof. Write p_i,q_j for their eigenvalues in
orthonormal eigenbases, U for the unitary change of basis and
c_ij=|U_ij|². All p_i,q_j belong to (0,1). Set

    Δ=tr(P+L+YY†)−r(1−2μ),      δ=1−8μ.

In this display Y denotes the overlap from C to B. As Y=−μ X^(-1) Z^(-1),
tr(YY†)=μ² tr(P^(-1)L^(-1)). Thus Q−20=2∑Δ and

    Δ=∑ c_ij (p+q+μ²/(pq)−1+2μ)
     =∑ c_ij (1−p)(1−q)(b−1),

where p=p_i, q=q_j, b=(μ+pq)²/(p(1−p)q(1−q)). In the eigenbases of
P and L the off-diagonal block of the first Schur complement has
entries −(μ+pq)U_ij. Normalizing the diagonal blocks to identity
therefore gives a contraction with entries −√b U_ij. Consequently
every row and column of (c_ij b) sums to at most one, while each of
(c_ij) sums to one. In particular

    2Δ ≤ ∑ c_ij (p−q)² (1−b),

by replacing 2(1−p)(1−q) by (1−p)²+(1−q)²−(p−q)². For r=1
this already gives Δ≤0.

We claim every summand after removing c_ij is at most
(1−√(8μ))². It suffices to consider b≤1, which implies
x=1−p−q>0. Put z=|p−q|√(1−b), a=p(1−p), h=q(1−q).
By Cauchy on the two real coordinates,

    2(μ+pq)+xz = 2√(ah)√b+|a−h|√(1−b) ≤ a+h.

Hence 2μ≤x(1−x−z)≤(1−z)²/4, proving the claim. As a result

    2Δ ≤ r(1−√(1−δ))²
        = rδ (1−√(1−δ))/(1+√(1−δ)).

Since ∑ rδ=1, on each term that could be positive we have r≥2
and δ≤1/2. If multiplicity two is absent we can replace these by
r≥3 and δ≤1/3. Summing proves all the stated conclusions.

### Cuts using the compressed fourth moment

These are stronger than the unconditional bound above when W is far
from 1/2. Keep W=Y/3=∑ rδ² with Y from note 112. With X denoting
the scalar fifth moment and x=Q−20 put m=71+W−32X. In every dimension

    max(x,2x−m) ≤ (6−4√2) min(W,1−W).                               (3)

Indeed the identity m=32∑μΔ still holds for signed Δ, by exactly
the cyclic trace computation above. Hence 2x−m=4∑ δΔ.
Discard terms with Δ≤0. For the remaining terms δ≤1/2 and

    4δΔ ≤ 2Δ ≤ rδ²/(1+√(1−δ))² ≤ (6−4√2) rδ².

On this range δ²≤δ(1−δ). The two sums of rδ² and rδ(1−δ)
over all modes are W and 1−W, proving (3). For integer coefficients
one can upper bound 6−4√2 by 11/32.

In span 19 the coefficient can be replaced by 6/25. Indeed on a
size-two piece, 2Δ≤g(δ)≤(12/25)δ², since g(δ)/δ² is increasing
by the positive power series coefficients and g(1/2)<3/25.

## The limits of the projection argument

The following are exact triples of projections with the correct reduced
ranks, span and cyclic trace. They have no specified GHZ event bases.
In particular they do not establish feasibility of a GHZ support.

For verification it is convenient to use the converse of the Schur
complement in Theorem 3.48bk. Take positive matrices 0<P<I, T>0, define
J=(I−P)^(-1/2) T (I−P)^(-1/2) and K=J(P^(-1)−I)J. Choose V Hermitian
with V−V²=J+K. Then L=(I−P)^(1/2)(V−J)(I−P)^(1/2)>0 since
V−J=V²+K. With X=√P, Z=√L and Y=−X^(-1) T Z^(-1) the context Gram
is positive of rank exactly twice the matrix size, by reversing both
Schur complements. Hence these are overlaps of three orthonormal
frames. Their cyclic products are −T, −X^(-1) T X and −Z T Z^(-1).
An extra size-one piece with cyclic product −μ for 0<μ≤1/8 can always
be made from the three unit vectors (1,0), (c,s), (c,−s), where
s²=1−c² and c²(1−2c²)=μ. In each example append the stated number
of such pieces and then a common state direction.

### All three products Hermitian, without alignment

Use T=I/16. Let P have diagonal entries (23±√457)/64. Then J+K=(2/9)I,
so one can take V with diagonal entries 1/2 and off-diagonals 1/6.
Here P and L do not commute. Add seven trines (μ=1/8). In the
notation of Theorem 3.48bj the nontrivial piece has u=9/32, v=31/64,
w=128/279 and Δ=457/17856, so Q=20+457/8928. Thus all three products
may be Hermitian even though the pair principal bases do not align.

The sharp structural upper endpoint for Q in Theorem 3.48bj is also
attained by such projection triples. Keep T=I/16 and put u=μ^(1/3).
Take d=μ/u, and choose P diagonal with the two roots of
p²−(1−u)p+μu=0. V has eigenvalues a,b solving v−v²=d. At the two
diagonal choices of V, the two values of 1−tr L have product
μ/u=u² and sum 1+4μ−u>2u, as in the endpoint calculation. A rotation
of V therefore gives v=u and hence w=u, attaining equality.

### Two products Hermitian, with no simultaneous real basis

Take T diagonal with distinct entries 36,37,38,39 divided by 400,
of sum 3/8. Set d=2/9. For each corresponding t take p to be the
larger root of d p(1−p)=t(p+t), and use these entries in a diagonal
P. Both roots belong to (0,1). Now J+K=dI. Put
V=I/3+B/3, where B is half the Gram of the unit vectors

    (1,0),     (1,√2 ω^j)/√3     for j=0,1,2,     ω=exp(2πi/3).

Since the frame sum is 2I, B is an orthogonal projection. Append
five trines. M_A and M_B are Hermitian, but M_C is not as [T,L]≠0.
Indeed the projections cannot have a simultaneous real form. If E_i
are the rank-one spectral projections of T for the first three listed
values, tr(E₁ L E₂ L E₃ L) is a positive multiple of
B₁₂ B₂₃ B₃₁=i√3/72. This trace would be real in a simultaneous real
basis. The argument uses that E_i are real polynomials in T.

### One product Hermitian, with Q strictly below 20

Start with V=diag(1/8,1/6), J having diagonals 1/12 and off-diagonals
1/120. Set K=V−V²−J>0 and D=(I+J K^(-1)J)^(-1). Then P=I−D and
T=D^(1/2) J D^(1/2) have the required relations above. Here
L=D^(1/2)(V−J)D^(1/2). Direct rational arithmetic gives

    tr T = tr(D J) = 229967/1675504,
    tr(YY†)=tr K(V−J)^(-1)=751/588,
    tr P + tr L + tr(YY†) − 2 + 2 tr T = −4075/246299088.

Add seven size-one pieces with μ=(1−tr T)/7<1/8. Thus tr M_A=−1
as required and Q=20−4075/123149544<20. Only M_A is Hermitian.

Run `python -S search/degree30/check_realpath.py` from the repository root.
It checks the rational inequalities, the negative excess example, and
an independent nonaligned rational Gram with the identities used in (2).
It does not look for event bases or check every illustrative example.
