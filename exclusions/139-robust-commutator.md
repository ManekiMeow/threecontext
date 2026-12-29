# A stable compressed-commutator bound

**Theorem 3.48bh.** For a positive (10,10,10) realization of any dimension, real or complex,
use X,Y,Z for the overlaps from B to A, C to B and A to C after removing
the state. Let M_A=XYZ, J_A=M_A−M_A† and cyclically. Thus

    H_A=I+4(M_A+M_A†)=A[2(A+B+C)−3I]²A on A,
    R=∑_A ‖J_A‖²_F,       W=(1/3)∑_A ‖H_A‖²_F.

As tr M_A=−1, H_A is positive semidefinite of trace one. Write
x=Q−20 where Q=6+2(‖X‖²_F+‖Y‖²_F+‖Z‖²_F). We obtain

    x ≤ (3/8)(1−W)+18000 R.                                      (1)

No Hermiticity, reality, neighborhood or minimal-dimension assumption
is used. The constant is coarse. We use x≤1/4 (Corollary 3.48h).
All non-operator norms below are Frobenius norms.

## A local estimate on any three frames

For three orthonormal r-frames, use the same notation locally, even
if the frames fail to satisfy the global trace identities. Put

    e=2(‖X‖²+‖Y‖²+‖Z‖²−r−2 Re tr M_A),    T=I+8M_A=H_A+4J_A,
    h=tr H_A,       f(t)=(1−√(1−t))².

Then

    e ≤ ‖T‖²/(2−√h)²                               if h≤1,        (2)
    e ≤ r f(a)+(8/5)‖T−aI‖²                      if a=h/r≤1/2
                                       and ‖H_A‖_op≤(19/25)².     (3)

For r=1, e≤0 by the three-vector Gram determinant.

Prove the two bounds first for generic frames, so all overlap singular
values belong to (0,1). Put P=XX† and L=Z†Z. Use orthonormal eigenbases
v_i and w_j of P and L, with eigenvalues p_i and q_j respectively. Write
p=p_i, q=q_j, u=⟨v_i,w_j⟩, m=⟨v_i,M_A w_j⟩. The Schur complement of
the A diagonal in the joint Gram matrix, after conjugating the other
rows by X and Z†, has diagonals P−P², L−L² and off-diagonal M_A−PL.
Normalizing gives a contraction. Thus

    b_ij=|pqu−m|²/[p(1−p)q(1−q)]       and      c_ij=|u|²

have row and column sums at most one for b and exactly one for c.
Since Y=X^(-1)M_A Z^(-1), ‖Y‖²=∑|m|²/(pq), giving

    e=2∑ (1−p)(1−q)(b−c) ≤ ∑ (p−q)²(c−b).                         (4)

The inequality uses 2(1−p)(1−q)=(1−p)²+(1−q)²−(p−q)².

For c>0 put d=Re[conj(u)(u+8m)]/c. When c>b, let
y=|p−q|√(1−b/c), z=1−p−q, α=p(1−p), β=q(1−q). Then

    2pq+(1−d)/4+|z|y ≤ 2√(αβ)√(b/c)+|α−β|√(1−b/c) ≤ α+β.

The first inequality takes the real part of (pqu−m)/u and the second
is Cauchy. Hence (1−d)/4≤z(1−z)−|z|y≤(1−y)²/4, also valid if z<0.
Thus d≥y(2−y).

Identifying v_i with the corresponding vector in the A frame gives

    (2√p−1)² ≤ ⟨v_i,H_A v_i⟩ ≤ ‖H_A‖_op ≤ h,

because Re⟨Bv_i,Cv_i⟩≥(p−√p)/2 by ‖2C−I‖_op=1. The same holds for
q. Thus y≤|p−q|≤min(1,√‖H_A‖_op)≤min(1,√h). In (4), for c>b we can therefore bound
c y² by c d²/(2−min(1,√h))² and use c d²≤|u+8m|². This gives (2),
with the denominator extended continuously to h>1.

Alternatively suppose y≤b₀<1, with b₀=19/25 under (3). For c>b we
have y²≤f(d) up to d=b₀(2−b₀) and y²≤b₀² thereafter. On both ranges
a nonnegative majorant is

    φ(d)=f(a)+f'(a)(d−a)+(d−a)²/[√(1−a)(√(1−a)+1−b₀)²].

Indeed, up to d=b₀(2−b₀) the tangent remainder is
(√(1−d)−√(1−a))²/√(1−a), bounded by the quadratic term. Thereafter
use φ(b₀(2−b₀))≥b₀² and monotonicity on [b₀(2−b₀),∞) for a≤1/2.
This bound is even nonnegative at negative d. Thus (4) is at most
∑_{c>0} c φ(d). Now ∑_{c>0} c d=Re tr T=h, and
c(d−a)²≤|(1−a)u+8m|². The quadratic coefficient is at most 8/5
since √(1−a)≥.707. This proves (3). For nongeneric frames one can
enlarge the ambient space and perturb to generic frames. The estimates
extend by continuity, taking a=h/r and b₀=max(19/25,√‖H_A‖_op) in the
approximation to (3) and retaining the displayed coefficient up to the
limit. Monotonicity there holds as long as a<b₀(2−b₀).

## A common triangular form

Choose orthonormal bases making X,Y,Z simultaneously upper triangular
as maps between the three spaces, arranging the diagonal products λ_i
in decreasing order of δ_i=1+8 Re λ_i. Indeed, for invertible overlaps
start with the ordered invariant flag for M_A and transport it by X^(-1)
and then Y^(-1). Z preserves the resulting flags since Z=(XY)^(-1)M_A.
The singular case follows by compact limits of generic frames. The
cyclic products are triangular with identical diagonals. In particular
δ_i≥0, ∑δ_i=1. Put w=∑δ_i². For each context, with N_A the strictly
upper triangular part of M_A,

    R_A=‖J_A‖²=2‖N_A‖²+4∑(Im λ_i)²,
    ‖H_A‖²=w+32‖N_A‖²,       0≤W−w≤(16/3)R.

Fix the outer context A minimizing R_A≤R/3. Split the indices after
k into two consecutive blocks. Each triple of diagonal blocks of the
overlaps is itself a triple of frame overlaps. Its local cyclic products
are the corresponding diagonal blocks of the global cyclic products by
triangularity. For either block ℓ and any real a,

    ‖T_ℓ−aI‖² ≤ ∑_{i in ℓ}(δ_i−a)²+32R_{A,ℓ},       ∑_ℓ R_{A,ℓ}≤R/3,

where R_{A,ℓ}=‖J_{A,ℓ}‖². Denote the top-right rectangles by U_X,U_Y,U_Z
and let l=‖U_X‖²+‖U_Y‖²+‖U_Z‖². The full e equals x, so

    x=e_1+e_2+2l.                                                  (5)

## Splitting at a gap

For R≥1/72000 the claim follows from x≤1/4 and W≤1, so assume
R<1/72000. If w≤1/3 then x≤1/4≤(3/8)(1−w). Otherwise δ_1≥w>1/3.
Take the first k≤3 such that δ_k−δ_{k+1}≥1/8. Such k exists. Otherwise
for j=1,2,3 the first j terms would sum to at most j/4+j(4−j)/16, by
summing δ_i−δ_t≤(t−i)/8 across i≤j<t≤4. Thus the spectrum is majorized
by (7,5,3,1)/16 padded by zeros, giving w≤21/64<1/3.

We claim

    e_1+e_2≤(3/8)(1−w)+18R.                                         (6)

In applying (2),(3) below, suppress the error 32R_{A,ℓ} in the
numerator. Its total cost is at most 18R since the coefficients are
at most 8/5. Put z=∑_{i>k}δ_i, w₂=∑_{i>k}δ_i². By (2) the tail costs
at most w₂/(2−√z)². For k=1, the first block costs at most zero, z≤2/3,
w₂≤δ_2 z≤z/2, and w≤δ_1=1−z. Thus the tail costs at most
(18/49)z≤(3/8)(1−w), using √(2/3)<5/6.

For k=2,3 we have δ_1≤9/16 since δ_1−δ_2<1/8. The first-block H_A
has operator norm at most δ_1+4√R_A≤9/16+4√(1/216000)<(19/25)² by
the Frobenius norm of its off-diagonal part. Hence (3) applies.
The variance ∑_{i≤k}(δ_i−(1−z)/k)² is at most v_k=k(k²−1)/(12·8²)
by summing pairwise squared differences divided by k. Also
0≤z≤1/2 since δ_1>1/3 and δ_2>δ_1−1/8.

Use f(a)≤(11/32)a² for a≤1/2, since (1+√(1−a))^(-2)≤11/32.
For the tail w₂≤z² and (2−√z)^(-2)≤3/5. Bounding w by
(1−z)²/k+v_k+z², it suffices to check

    (11/32)(1−z)²/k + (8/5)v_k + (3/5) z²
           + (3/8)[(1−z)²/k+v_k+z²] ≤ 3/8.

This is convex in z. Its values at z=0 and z=1/2 are at most
1919/5120 for either k, by substitution. This proves (6).

## Controlling the off-diagonal blocks

Write F_A for the top-right block of M_A. Let r₀ be twice the sum of
the squared norms of all strictly upper triangular parts inside the
two diagonal blocks, across all contexts. Thus 2∑‖F_A‖²≤R−r₀.
From M_A X=X M_B,

    M_{A,1}U_X−U_X M_{B,2}=X_1 F_B−F_A X_2.

The diagonal parts on the left differ by at least g=1/64 in real part.
The strictly upper parts have norms summing to at most √r₀ by Cauchy.
The diagonal contribution therefore has norm at least g‖U_X‖ while
the strictly upper terms together have norm at most √r₀‖U_X‖.
Since √r₀<g, summing squares over the cyclic equations gives

    (g−√r₀)² l ≤ 4∑ ‖F_A‖² ≤ 2(R−r₀).

This yields l≤2R/(g²−R), since
R(g−√r₀)²−(g²−R)(R−r₀)=(R−g√r₀)².
Replacing w by W costs at most 2R. Together with (5),(6), this proves
(1), since 4/(1/64²−1/72000)+18+2 < 18000.

## Existing trace variables

In the two-root relaxation let u,v be the sums over all ordered degree
classes of the full root entries cbabc and cbacb respectively. Each is
an expectation per event, including the state, with B,C in random order.
Thus 30u and 30v equal the sums of squared Frobenius norms and real
traces of squares, respectively, of the three **full** cyclic products.
Removing the state subtracts three from each sum. Consequently

    R=60(u−v),     W=320(u+v)−71.

In this notation (1) is the single linear cut

    47−Q+1079880u−1080120v ≥ 0.

The large coefficient makes this useful primarily when R is nearly
zero.

## Why an unrestricted linear cut in Q,W,R,D alone has a limit

**Proposition 3.48bi.** The four points below are rounded diagnostics from four
relaxations, with x=Q−20. Treat each displayed decimal as exact, or
allow independent errors up to 10⁻⁵ on the four coordinates.

    run      x           W           R          D
    s19   .07513837   .81821755   .02772622   1.12082797
    wg    .07918556   .82478544   .02803727   1.11692747
    sl    .07969310   .82032261   .02830110   1.11551635
    j19   .08917819   .83912837   .04546245   1.07818752

All four boxes lie strictly inside the convex hull of (x,W,R,D) from
triples of rank-nine real reduced projections with tr ABC=−1 in
dimension 18. Thus no linear inequality in these four quantities
alone deduced solely from that projection geometry can separate even
these particular relaxed points. This includes a single scalar linear
R cut from spectral or Horn inequalities with no event input. Event
bases, additional moments, or nonconvex restrictions can change this
conclusion. These examples do not assert that any GHZ event basis
exists. They describe the limitation of a relaxation only.

Use the notation above and D=2∑_{cyclic}tr(ABA−A/4)² as in
note 102, on the state complement. Here are five points, listing
the first two as the endpoints of a segment.

    A        0     1          0             [3/8,11/8]
    B        0     1/2        0             37/32
    C        1/4   5/8        45/512        51/64
    F        0     377/512    3465/16384    453/1024

For A use eight trines plus three lines in a plane, two perpendicular
and a third arbitrary. The three squared cosines are 0,t,1−t there.
The contribution to D equals 11/8−4t(1−t). For B use seven trines
plus two identical planes of three lines with squared cosines p=1/16,
q+r=13/16, qr=1/16. Choose the three overlaps with negative product
−1/16. Their Gram with diagonal one is positive of rank two by its
principal minors. Each plane contributes 1/2 to tr H_A and 37/64
to D. The trines each have cyclic product −1/8, H_A=0, D=0.

For C and F use seven trines plus three rank-two projections in four
dimensions. Use the B and C projections in §1 of [note 111](111-upper-endpoint.md). To obtain
C take its A projection also. To obtain F average the two triples
where the A projection instead has columns

    (1,0,0,√15)/4,     (0,√15,±1,0)/4.

Use weights (1+8/√105)/2 on the minus sign and (1−8/√105)/2 on the
plus sign, so that the mean of ∓√105 is 8. In each case the four-dimensional part has tr ABC=−1/8. Direct
multiplication gives the table. The checker verifies F and C with
integer operations in the radical basis generated by √3,√7,√15.
The average for F is legitimate since the claimed inclusion concerns
a convex hull.

The construction only uses the trace condition on the cyclic product.
In particular the endpoints of the A segment can have repeated subspaces.

Indeed let c=4x, f=(R−45c/512)·16384/3465,
b=2(1−W−3c/8−135f/512), a=1−b−c−f. Then the target equals
a A+b B+c C+f F with the D coordinate of A given by

    (D−37b/32−51c/64−453f/1024)/a.

At the four displayed points the values (a,b,c,f,D_A) are approximately

    s19   .55837   .13488   .30055   .00620    1.29417
    wg    .56994   .11238   .31674   .00094    1.28815
    sl    .56032   .11957   .31877   .00134    1.28972
    j19   .55754   .01902   .35671   .06672    1.33159

The checker verifies strict convex inclusion by testing every corner
with fractions, an affine test after multiplying by positive a.

From the repository root, run

    python -S search/degree30/check_robust.py
    python -S search/degree30/check_barrier.py

The first checks the rational constants in the proof of (1). The second
checks C, F and the convex coefficients, independently of any solver.
These boxes concern specific **rounded** coordinates. This is neither
a sign certificate for solver residuals nor a claim about all other
statistics of these runs.
