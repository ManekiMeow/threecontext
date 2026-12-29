# The lower spread endpoint in dimension 19

**Theorem 3.48y.** Every positive (10,10,10) realization of span 19, over ℝ or ℂ,
satisfies

    Q > 39/2 + 3 − 3√3/2.

Here Q counts both orientations and includes the state. A maximum-
probability event has three neighbours on one side. We show that no
two of them share another partner, and use interlacing on these three
coordinates. The proof uses no graph catalogue or low-degree theorem.

## 1. Geometry and notation

By (3) of [Theorem 3.48l](106-spread.md) it suffices to rule out equality.
Suppose equality holds. Write Π_X for a context projection, P_X for
its part off the state ψ, and E=∑P_X−(3/2)I off the state, Eψ=0.
Remove the seven common trine planes and the state as in
[Theorem 3.48l](106-spread.md). Put

    h=(1−√3)/4,     r=1/2−h,     t=1/2−h/3,     ℓ=√(3(1−r)t/4).

On the four remaining coordinates each P_X has rank two and
E=h(I−4vv†) in a common real basis. Indeed the equality coupling
in that theorem goes only from the largest to the smallest cosine.
In the two principal planes of B,C let p₁,m₁ and p₂,m₂ be the
positive and negative principal vectors, for cosines 1/2−h and
1/2+h respectively. P_A fixes m₁ and kills p₂. On p₁,m₂ it has
rank one with first diagonal (T−2q)/2=4h² in the notation of
that proof. A common phase on one principal plane makes this
matrix real. Thus E equals h on m₁,p₂. On p₁,m₂ it has diagonal
−h±4h² and off-diagonal of magnitude √(4h²(1−4h²)), giving
eigenvalues h and −3h.

By tr(P_X E²)=1/4 from [Lemma 1.1](01-basic-bounds.md),
‖P_X v‖²=r. Choose the first residual column along P_X v.
Orthonormal columns U_X for the residual X space then have the form

    U_X = ( √r v + √(1−r)e_X,    √t e_X^⊥ + √(1−t)f ).

Indeed ∑P_X v=3rv, so the real unit vectors e_X form a trine.
The second column lies in the span of the common quarter-turn
e_X^⊥ and the remaining unit vector f. The three outer products
of the quarter-turns are linearly independent and sum to (3/2)I
on the trine plane. The second columns must supply
(3/2+h−3(1−r)/2)I there, so their squared coefficients are t.
Choose these coefficients positive. The vanishing mixed block
with f forces its coefficients to have common sign.

Take B at angle +120° from A. Write

    R = U_B†U_A = U_C†U_B = U_A†U_C = [ (3r−1)/2     ℓ     ],
                                          [   −ℓ      1−3t/2 ]
    H = diag(1−4h²,4h²),       S=√H,      Y=S R S⁻¹.

Choose unit events g_i with s_i=⟨ψ,g_i⟩=√p_i positive. For i in X
put y_i=S U_X†g_i. By U_X†(4E²)U_X=H and Lemma 1.1,

    ‖y_i‖²=δ_i=1−9p_i,         ∑_{i∈X} δ_i=1.

Even over ℂ the components of each y_i have a common phase up to
real signs. Indeed the compression of [Π_B,Π_C] to A vanishes on the
state and shared trine coordinates, and is the nonzero real skew
matrix (Rᵀ)³−R³ on the two residual coordinates. The expectation on
every A event vanishes by triangle freedom.

For i in A and target B put M=Π_A Π_B Π_A on A, q=M_ii
and z=‖Π_B Π_C g_i‖². Define

    D=S⁻¹(RᵀR−I/4)S⁻¹,                  V=D+I/4,
    W=S⁻¹(R²(Rᵀ)²−I/16)S⁻¹+I/16.

Direct compression, using 1/4,1/16 on each trine coordinate, gives

    M_ij = I_ij/4 + 3s_i s_j/4 + y_i†D y_j,
    q = 3p_i + y_i†V y_i,
    z = 3p_i/2 + y_i†W y_i.                                          (1)

For the reverse orientation replace each matrix by its conjugate by
diag(1,−1), denoted by a bar. A reversal of the common quarter-turn
interchanges the two sides. Decimals below are exact rationals.

## 2. A row with three neighbours

Let e=min δ_i. By [Corollary 3.2](03-dimension-19.md) and the deficit
sum we have 0<e≤.1. Use any triangle-free extension of the support.
For an event with neighbour probability mass m in B,

    mq≥p_i,       (1−m)z≥p_i.

These are Cauchy on Π_B g_i and Π_B Π_C g_i, supported respectively
on neighbours and non-neighbours by triangle freedom.

Fix x in A with δ_x=e. Write p=p_x and q,z for its entries.
Since V≺.585I, W≺.303I, we have q<1/2 and z<1/5. Thus the
degree on each side is three or four, by the two inequalities and
p_i≤p. Degree three requires q≥1/3 and degree four requires z≥1/6.
The latter cannot hold on both sides since (W+W̄)/2≺I/6.
Choose B of degree three. Up to a common phase write

    y_x=√(e/U) u,        u=(1,w)ᵀ,        U=1+w².

The first component is nonzero since V₂₂<1/3. From uᵀVu≥U/3 we
get −.12<w<1.14. Throughout this interval 144‖Du‖²<35U.

Call another A event a partner if it shares a B neighbour with x.
For a missing j we have M_jx=0, so Cauchy on (1) gives

    δ_j ≥ f=(1−e)U/((1−e)U+144e‖Du‖²) ≥ (1−e)/(1+34e).               (2)

Two missing partners would cost at least 2f+8e>1 in total deficit
since 272e²−28e+1>0. Hence there are n=8 or n=9 partners. Put
Δ=f−1+9e. When n=8 the missing deficit is at most 1−9e, so Δ≤0
and e≤26/306.

## 3. No repeated partner

Let v range over the three neighbours. Set G_v=⟨g_v,g_x⟩. Two
matrices needed below are

    B₀=S⁻¹(R+2(Rᵀ)²)S⁻¹,
    Z=S⁻¹(RRᵀR−R/4)S⁻¹−B₀/4.

Then

    G_v=3s_v s_x+y_v†B₀ y_x,         ∑ G_v y_v=Y y_x.                 (3)

Indeed ⟨g_v,Π_C g_x⟩=0 by triangle freedom. Add twice this quantity
to G_v. The state contribution triples and the trine contribution
vanishes, since on the trine lines the map A→B plus twice the map
A→C→B is zero. The sum in (3) expands Π_B g_x.

Put β=∑δ_v. From (1) and mq≥p,

    β≤3−(1−e)/q≤5.265e,    β≤1−7e,    δ_v≤β−2e≤min(3.265e,1−9e)<.267.

By convexity ∑δ_v²≤(β−2e)²+2e². In particular

    ∑δ_v² ≤ min(.085,.33−3e).

Indeed use (3.265²+2)e² up to e=1/12.265 and (1−9e)²+2e² afterwards.
The latter is decreasing here and its difference from .33−3e is
(e−.1)(83e−6.7).

For each v let m_v be its reverse neighbour mass towards A and
ξ_v=9m_v−3. Using (1−m_v)z_v≥p_v and (1) backwards gives, for λ>0,

    ξ_v≤6−(1−δ_v)/z_v≤36λ² y_v†W̄ y_v+6(1−λ√(1−δ_v))².

This follows from (1−δ_v)/z_v+36λ²z_v≥12λ√(1−δ_v).
Since √(1−δ_v)>.85, the last square including its factor six is
at most 1.8δ_v² for λ=1, and .06+.54δ_v+1.6δ_v² for λ=.9.
Summing with N=∑ y_v y_v† gives

    ∑ ξ_v ≤ 36 tr(W̄ N)+.153,
    ∑ ξ_v ≤ 29.16 tr(W̄ N)+1.248−8.58e.                               (4)

Set b=B₀u, c=Yu, C=pI+(e/U)bbᵀ and N₀=e ccᵀ/(Uq). Then

    N ⪰ N₀,                    tr(CN)=e uᵀVu/U.

The first is Cauchy in (3) with ∑|G_v|²=q. For the second, expand
∑|G_v−3s_x s_v|²=q−3p−pβ using ∑s_v G_v=s_x and use (3) again.
With a=e uᵀVu/U−tr(CN₀) the following two choices of L give

    λ=L−1.248+8.58e−29.16 tr(W̄ N₀)>0,         λ C ≻ 29.16 a W̄,        (5)

    L=2+7e   and   L=1+6e+2f+40eΔ.

These are two-variable polynomial signs after clearing positive
denominators, checked below. As a=tr(C(N−N₀))≥0, testing (5) on
N−N₀ and dividing by a gives ∑ξ_v<L. If a=0 then C≻0 forces N=N₀
and λ>0 gives the same conclusion.

In units of 9p_i=1−δ_i the three reverse lists count x three times.
If n=9, this gives ∑ξ_v≥2−2e. Any repeated partner adds at least
9e by the unit sum of deficits, which contradicts the first bound.
If n=8 and j is missing, the baseline is 1−2e+δ_j and a repeated
partner adds at least 8e+δ_j. This contradicts the second bound by
(2) since Δ≤0. Thus **no two neighbours of x share another A event**.

## 4. Interlacing on the neighbours

Here is a general observation, valid in every dimension. Let the
reduced principal cosines of A,B be κ₁≤⋯≤κ₉. Let x have d≥2
neighbours v in B and suppose no two of them share another A event.
Write q_v=‖Π_A g_v‖². Then

    max_v (q_v−|G_v|²) ≥ κ_{d−1}².

Indeed Π_B Π_A Π_B on B has eigenvalues κ₁²,…,κ₉²,1. Subtracting
|Π_B g_x⟩⟨Π_B g_x| lowers the d-th smallest eigenvalue no further
than κ_{d−1}² by rank-one interlacing. The largest eigenvalue of any
d-dimensional compression is at least this d-th eigenvalue. On the
neighbours that compression is diagonal, since off the diagonal
the only shared A event is x.

Here d=3 and κ₂²=1/4, so choose v with η_v=q_v−1/4−|G_v|²≥0.
Absorb the phase of y_x into all residual coordinate vectors so that
y_x=√(e/U)u. By (1) and (3), writing vectors in blocks,

    t_v=(3s_v,y_v)ᵀ,       g=(√p,√(e/U)b)ᵀ,    G_v=t_v†g,
    J=diag(1/12,D̄)−gg†,      η_v=t_v†Jt_v.

Evaluate ⟨g_v,Π_A Π_B g_x⟩ in two ways. The diagonal compression
above gives (q+1/4+η_v)G_v. The trine contribution to the map
A→B→A→B is one quarter of that to A→B, so (3) gives the other
expression G_v/2+y_v†Z y_x. Hence

    y_v†Z y_x=(q−1/4+η_v)G_v.

Since ‖B₀‖<6/5, δ_v<.267 and e≤.1, (3) gives Re G_v>0.
Put d=Zu and define the Hermitian form on t=(t₀,t') by

    L(t)=Re( t₀ [√(e/U) t'† d − (q−1/4)t†g] ).

We have L(t_v)≥0 because t₀=3s_v>0.

## 5. The remaining two neighbours

The chosen v must leave enough in (4) for the other two neighbours.
Use the lower bounds R₀ on ∑ξ_v from §3, weakened by a nonpositive
term when n=8.

    R₀=2−2e          for n=9,       R₀=1−2e+f+60eΔ    for n=8.

Put μ=3, ν=0 up to e=.088, and μ=2, ν=.104 above .088. Then

    P = μC+νI−W̄ ⪰ 0,
    tr(PN) ≤ A = μ e uᵀVu/U + ν(1−7e) − (R₀−.153)/36.

Indeed μp+ν≥.304 and W̄≺.303I. The upper bound follows from (4),
tr(CN)=e uᵀVu/U and tr N=β. Write c₀=√(e/U)c. By (3) and Cauchy
on the other two neighbours in this positive form,

    (q−|G_v|²)(A−y_v†P y_v) ≥ (c₀−G_v y_v)†P(c₀−G_v y_v).

On expansion the fourth-order terms cancel. Thus F(t_v)≤0 where

    F(t)=q t'†P t' − 2 Re((t†g)c₀†P t')
         + ‖t‖² c₀†P c₀ − (q‖t‖²−|t†g|²)A.

But on the entire parameter range the following form is positive
definite with these multipliers.

    F(t) − α t†Jt − γ√p L(t),                                         (6)
    α=11/(40+60w²),       γ=(9/(1+4(w−1/8)²)−1)/2.

This is the last polynomial sign check below. Both multipliers
are positive and ‖t_v‖²=1. Since t_v†Jt_v=η_v≥0 and L(t_v)≥0,
(6) contradicts F(t_v)≤0. ∎

## Exact sign checks

Run from the repository root

    python -S search/degree30/check_lower_analytic.py

The checker encloses all coefficients by rational intervals with
outward rounding. For each variable on [a,b] it substitutes
(a+bt)/(1+t) and clears the positive denominator. Strict positivity of
all coefficients proves the sign on the whole closed rectangle,
including the leading term at infinity. It divides [−.12,1.14] at
.4 and .8, and [0,.1] at .06 for (5) or at .088 for (6).
When n=8 we only need the first e range for (6) since e≤26/306.

For (5) test the leading entry and determinant after multiplication
by U²q and the positive denominator of f when present. To reproduce
(6) put σ=c₀†P c₀−qA, θ=A+α and τ=q−1/4. The blocks of its matrix are

    j = σ−α/12+p(θ+γτ),
    B = σI+qP−αD̄+(e/U)(θbbᵀ−bcᵀP−Pcbᵀ),
    √(ep/U) l = √(ep/U)((θ+γτ/2)b−Pc−γd/2)   (lower left).

Let m be the product of the denominators of R₀, α and γ, using
1 for R₀ when n=9 and taking γ with 1/2 in its numerator.
The checker forms j'=U²mj, B'=U²mB and l'=Uml. The Schur complement
test is B'≻0 and

    j' det B' − epU l'ᵀ adj(B')l' > 0.
