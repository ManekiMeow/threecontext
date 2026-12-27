# The small eigenvalue and the two exceptional span dimensions

Work over either field on the actual span of a positive (10,10,10)
realization. On the orthogonal complement of the state let P₁,P₂,P₃
be the reduced rank-nine context projections, F their sum and
S=2F−3I=2E. Write the span dimension as 19+q. As in
[note 101](101-angle-all.md), mark the q smallest eigenvalues s of S
and set e_j=3+s_j on those positions, e=∑ e_j. Each e_j>0. The
18 unmarked positions have sum −e. Both signs occur there by
[note 121](121-large-angle.md). We have

    ∑ s²(3+s)=6,     −3/2 ≤ s < 6/5 on the unmarked positions,

and each pair of distinct unmarked positions has sum at least −2.

## The number of negative directions after marking

**Theorem 3.48ax.** If k unmarked eigenvalues are negative, then **q≤2k** and there are at
least **9−2k** mutually orthogonal common trine planes. In particular
if k=1 the three reduced projections split as seven common trines
and three rank-two projections on a space of dimension 4+q, q≤2.
The trines follow from the negative inertia of the compression even
when the original S has many additional negative directions.

*Proof.* For k≥5 this follows from q≤9. Otherwise let U be the top
18-dimensional spectral subspace. Enlarge the compressions to rank-nine
projections Pᵢ′ on U as in note 101. Thus

    S′=2∑ Pᵢ′−3I=S|_U + J,      J≥0,      tr J=e,      tr S′=0.

Apply the subspace argument of [note 94](94-dimension-spectral.md)
to the three enlarged projections, prescribing the k negative
directions of **S|_U**. It gives a 4k-dimensional V⊂U through those
directions meeting each enlarged range in dimension at least 2k.
This holds even for noncomplementary triples by approximating them
with complementary triples and taking a convergent subsequence of V.
The intersection dimensions can only increase at a limit.

Then tr(P_V S′)≥0. On L=U⊖V the compression of S′ is nonnegative
since S|_U and J are both nonnegative there. Both traces must be zero.
In particular L⊂ker J. For each enlarged projection its trace on V
is exactly 2k, accounted for by its intersection. Thus it preserves
both V and L. For x∈L the compression of Pᵢ sends x to Pᵢ′x since
the three positive corrections vanish there. This is the entire
image under Pᵢ, since

    ‖Pᵢ x‖² = ⟨x,Pᵢ′ x⟩ = ‖Pᵢ′ x‖².

Hence L reduces the original projections and S vanishes there.
By [note 114](114-rank-trines.md) it splits into 9−2k trines.
Their orthogonal complement has dimension 4k+q spanned by three
ranges of dimension 2k, so q≤2k. At k=1 eight trines are excluded
by [Theorem 3.76](13-pair-reduction.md). ∎

There is a quantitative version for k≤4. Prescribe only the k largest negative
magnitudes among the unmarked positions and let h be the sum of the
remaining negative magnitudes there. Then

    2∑ ‖P_L Pᵢ (I−P_L)‖²_F  ≤ tr(P_V S′) + tr(P_L J) ≤ h,
    ‖P_L S P_L‖₁ ≤ 2h.

In fact the negative part of the compression of S to L has trace at
most h, and tr(P_L S)=−tr(P_V S′)−tr(P_L J).
For the first bound let X and N be the compressions to L of Pᵢ′ and
Pᵢ respectively. Then 0≤N≤X≤I, hence

    ‖P_L Pᵢ (I−P_L)‖²_F = tr(N−N²) ≤ tr(X−X²) + tr(X−N),

by expanding in the positive correction X−N. Also tr(X−X²) is the
corresponding quantity for the compression of Pᵢ′ to V, which has
at least 2k eigenvalues one. On the rest x(1−x)≤x. Summing proves the
estimate including leakage into the marked space.

## When can the 1/√2 bound fail?

**Theorem 3.48ay.** Write c=1/√2. If every nonzero eigenvalue of S has magnitude at
least c, exactly one of the following holds.

* The span has dimension 19. The only nonzero eigenvalues are c,c,−c,−c.
* The span has dimension 20 or 21. Exactly seven common trines occur.
  The only nonzero **unmarked** eigenvalues are a,−b with c≤a<b≤1.
  In this case Q<20, and b=1 precisely in dimension 20.

Thus the 1/√2 bound of [note 127](127-rank-two.md) holds also in
every dimension ≥22, or whenever Q≥20, or when there are fewer
than seven trines. Except for the first alternative it is strict
under each of these additional conditions.

*Proof.* The cost s²(3+s) increases with magnitude on each unmarked
sign. Two of each sign already cost six. Equality forces the first
alternative since each marked position has positive cost. Two or more
positive values and only one negative would force that negative
magnitude to be at least 2c by the trace. Their combined cost is
at least 3+c+2(3−√2)>6.

Suppose there is one positive a and at least two unmarked negatives.
Then a<1 by their combined cost, so e≥2c−a>2/5. For exactly two
negatives e≤2−a<13/10 by the two-position bound. The marked cost
is then at least e(3−e)²>2 on this interval, while the unmarked cost
exceeds four. For three or more negatives e≥3c−a>1. Each marked
magnitude is at least c and at least 3−e, so the marked cost is
at least e max(c,3−e)²≥(3−c)c². One positive and three unmarked
negatives together with this cost already require (15−3c)/2>6.

There remain one positive a and one negative −b with b=a+e.
By the trine result q≤2, and [note 127](127-rank-two.md) excludes
q=0. Pad e₂=0 when q=1. Expanding the cost at a,−b,−3+e₁,−3+e₂ gives

    (1+a)(1−b)(2−e) = e₁ e₂ (4−e).                             (1)

Since e<b≤3/2 this gives b≤1 with equality precisely for q=1. ∎

## Exact moment curve for the two exceptional dimensions

Here it suffices to assume q>0 and that only a and −b are nonzero among
the unmarked positions, even without the lower bound c. Equation (1)
and the preceding trine reduction still apply. Define

    t=(1+a)/2,       r=(1−b)/2,       d_j=1−e_j/2,
    Δ=t r d₁ d₂,     ρ=(Q−18)/2.

Let H be the Gram matrix of the thirty unit events minus identity.
After removing the eigenvalues 2, sixteen copies of 1/2 and nine
copies of −1, the four remaining values t,r,−d₁,−d₂ are roots of

    h(h+1)(h²−ρ) + Δ.

Indeed the spectrum follows from the frame, including the padded −1
in dimension 20. The four values have sum −1, square sum 1+2ρ and
cube sum −1, since tr H³=0 by triangle freedom. Newton's identities
give the polynomial and their fourth and fifth power sums 1+2ρ²−4Δ
and −1+5Δ. In the notation of [notes 102](102-coupled-angles.md)
and [127](127-rank-two.md) this gives

    ρ = t² + Δ/[t(t+1)],
    Q = 18+2ρ,     D+2C = 147/8+2ρ²−ρ−4Δ,      X = 9/4+Δ/2.

In dimension 20 these are exact one-parameter formulas with Δ=0.
In either case Δ/t≤r≤1−t so ρ<1 and **Q<20**. In dimension 21
the increase of X above 9/4 is at most quadratic in u=1−a, since
e≤u and (1) gives

    0 ≤ 1−b ≤ e²/[(1+a)(2−e)] ≤ u²/(2−u)².                    (2)
