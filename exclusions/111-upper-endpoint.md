# The upper endpoint is impossible

**Theorem 3.48s.** In any positive (10,10,10) realization, real or complex
and in any dimension, the ordered overlap sum satisfies

    Q = ∑_{A≠B} tr(Π_A Π_B) < 81/4.

This rules out equality in [Corollary 3.48h](101-angle-all.md).
The proof uses the individual event vectors in the equality geometry.
An [analytic alternative](111-weighted-proof.md) branches off at (3)
below and uses no optimization certificate. Both proofs leave open
the interior of the overlap interval.

## 1. The four remaining dimensions

Suppose Q=81/4. The span then has dimension 19. Write Ψ=ψψ†,
F=∑Π_A and E=F−3I/2 on the state complement, with Eψ=0.
Use the seven shared trine planes of [Theorem 3.48l](106-spread.md).
In the remaining four dimensions take the positive and negative
principal vectors of Π_B+Π_C−I for cosines 1/4 and 3/4, in that order.
In the coupling in that proof only the smallest-to-largest entry is
nonzero, and it equals (3/4−2·1/8)/2=1/4. Thus Π_A fixes the second
axis and kills the third, and has diagonal 1/4 and 3/4 on the first
and fourth. After a phase choice between the two principal planes,
orthonormal columns for A, B and C in these coordinates are

    A: (1/2,0,0,√3/2), (0,1,0,0)
    B: (√(5/8),−√(3/8),0,0), (0,0,√(7/8),−√(1/8))
    C: (√(5/8), √(3/8),0,0), (0,0,√(7/8), √(1/8)).

Use M,N for the compressions to A of Π_B,Π_C. Write H,J,L for the
compressions to A of 4E²,E,Π_B−Π_C respectively. Here J and L are
local operators, distinct from the sums of squared norms in note 102.
They and H vanish on ψ and the trine coordinates. Directly,

    M,N = I_A/4 + 3Ψ/4 + (J ± L)/2,
    H = diag(3/4,1/4),    J = diag(0,1/4),    L = −(√15/8) [0 1]
                                                           [1 0]

on the residual two coordinates in the last line. The compression of
[Π_B,Π_C] is zero elsewhere and real skew here with upper entry √15/32.
For each A event g_i its expectation vanishes by triangle freedom.
Hence the two residual coordinates of g_i are real up to **one phase
per event**, including when either coordinate vanishes.

In the event basis put p_i=|⟨ψ,g_i⟩|², δ_i=H_ii=1−9p_i by Lemma 1.1,
j_i=J_ii, l_i=L_ii. For all i,k in A, including i=k,

    4 |L_ik|² + 5 |H_ik−2J_ik|² = 5 δ_i δ_k.                           (1)

Indeed on the two real coordinate vectors after multiplication by √H
this is the two-square identity (ad+bc)²+(ac−bd)²=(a²+b²)(c²+d²).
Phases cancel in the squares. On dropping the event index we obtain

    0 ≤ j ≤ δ,     l²=5j(δ−j),     (4δ+8j)/3 ≤ 1−p,     11δ+24j ≤ 8.   (2)

The last two equivalent bounds use the squared length of the residual
part. We also use their products by j. Since δ≤3(1−p)/4, p≥1/33.

## 2. Diagonal identities and degree limits

Write q=M_ii, q'=N_ii, u=Π_C Π_B g_i and v=Π_B Π_C g_i. In particular
j=q+q'−1/2−3p/2, l=q−q'. Multiplying the displayed residual matrices
and adding back the trine and state components gives

    64 (M²)_ii           =  4+60p+30j+20l+5δ,
    64 Re(MN)_ii         =  4+60p+10j−5δ,
    32 ‖u‖²              =  2+30p−5j+l,
    128 Re⟨u,v⟩          = −4+132p−δ+14j,
    8 Re(HM)_ii          =  2δ+j+2l,
    4 (H²)_ii            =  3δ−2j,
    32 · 4 ‖E Π_B g_i‖²  =  3δ+24j+6l,
    512 · 4 ‖E u‖²       = 27δ+18l.                                     (3)

The ordered sums of [note 102](102-coupled-angles.md) are D=51/64
by the cosines and C=585/64 by summing the third line. The optional
[algebra check](../search/degree30/audit_upper.py) uses SymPy.

For w supported on k events of one context, compression of the positive
operator 9Ψ+4E² to those events has trace k. Thus

    k ‖w‖² ≥ 9 |⟨ψ,w⟩|² + 4 ‖Ew‖².

Take a maximal triangle-free extension as in [note 103](103-whole.md).
The projections Π_B g_i and u are supported respectively on B neighbours
and C nonneighbours of i. For degrees a towards B and b towards C,

    a q ≥ 9p+(3δ+24j+6l)/32,     (10−b) ‖u‖² ≥ 9p+(27δ+18l)/512.        (4)

If a≤1 the first gives 79δ−24j+30l≥64. If b≥7 the second gives
325δ−240j+30l≥256. Neither is possible when δ=0. When δ>0, squaring
and using (2) gives 30l<9δ+216j and 30l<27δ+1008j. Substitution
contradicts respectively 8 and 32 times 11δ+24j≤8. Thus every side
degree is in 2 through 6.

## 3. Joint entries and traces

Here are the additional averaged tests in
[curvature.py](../search/degree30/curvature.py), also valid away from
the endpoint. Use the phases ⟨ψ,g_i⟩=√p_i and t_i=10p_i. Brackets
include the profile indicator as in note 102. For i≠k in A append
H_ik to the real Gram of the three complex scalars √(t_i t_k), M_ik,
N_ik. Indeed, as operators on A,

    H = I_A+4 Π_A(Π_B Π_C+Π_C Π_B)Π_A−9Ψ.

So the first mixed entry is 4[h+h']−(9/10)[t_i t_k] for
h=√(t_i t_k) Re⟨Π_B g_i,Π_C g_k⟩ and h' with B,C exchanged. These
are known marks. Use |H_ik|²≤δ_i δ_k and the real two-by-two PSD
test with diagonal t_i δ_k,t_k δ_i and off-diagonal √(t_i t_k) Re H_ik.
For either orientation impose 9(t_i+t_k)≤16+54h by
[Proposition 3.92(b)](13-pair-reduction.md).

With X as in [note 104](104-angle-overlap.md), these entries also obey

    ∑_{A≠B} Re tr(H_A Π_B) = Q+16X−54,
    ∑_A tr H_A² ≤ 16 tr(F E⁴) = 160X−16(D+2C)+8Q−207.

Here H_A is extended by zero off A. For the first identity expand H
above and cyclically rotate the two length-five products in each
summand. The second uses compression followed by the corrected moment
identities of note 104. The state and extra zero eigenvalues of F do
not contribute. In the program the off-diagonal sums over a partner
have factor nine and the sums over ordered sides and first events
have factor sixty.

At the endpoint [boundary.py](../search/degree30/boundary.py) imposes
(1) on this same Gram, substituting J_ik=M_ik+N_ik−3√(p_i p_k)/2
off the diagonal. It imposes (2)–(4) averaged at each ordered degree
pair, with linear quantities scaled by 20 and quadratic ones by 400.
All these equations retain complex inner products before taking real
parts.

## 4. Integer separation

Run from the repository root with the Python standard library.

    python -S search/degree30/verify_upper.py

The [verifier](../search/degree30/verify_upper.py) rebuilds the
[whole model](103-whole.md) with the degrees just proved, the
dimension-19, second-projection and joint angle tests, and the wedge
and four-cycle bounds of [note 109](109-walks.md). In the latter
take λ=95/144 since κ_max=3/4, and t_i≥10/33. It adds §§1–3 above.
There are 42,537 variables including the constant, 10,521 equations,
42,468 scalar inequalities and 4,923 Gram blocks. No graph symmetry
is assumed. The [certificate](../search/degree30/upper_endpoint.json.gz)
contains signed equation multipliers, nonnegative inequality multipliers
and integer lower triangular factors R giving PSD multipliers RRᵀ.

For completeness the residual cost uses the following triangle bounds.

* Each ordinary auxiliary has absolute value at most ten by the
  normalizations in notes 102, 103 and 109. The new Gram entries use
  ‖H‖≤3/4. For the budget variables use the maximum over templates of
  the frequency coefficient magnitude plus the largest deficit
  coefficient magnitude. In each template the sum of distinct deficit
  marks is at most its frequency, and the representative frequencies
  sum to at most one.
* Every profile Gram entry, energy and through term has magnitude at
  most ten times its profile frequency. Sum the absolute residuals
  attached to each frequency variable. In either root arrangement
  the frequencies with multiplicity sum to one. Hence the largest
  such cost divided by multiplicity, rounded up, suffices per arrangement.
* For a fixed kind of scalar product indexed by a pair profile and
  fixed orientation index, the distinct representatives are disjoint
  profiles, with total frequency at most one. Bound their combined
  error by ten times the largest absolute residual. This applies also
  to entries indexed by endpoint degrees on an edge. In the verifier
  these groups are named `special`.

The exact output gives a contradiction since each weighted Gram
trace and scalar inequality is nonnegative, whereas

    0 ≤ weighted sum ≤ −9994618673419926143292797883
                        +6790093652635377944938461106
                      = −3204525020784548198354336777 < 0.

This finishes the proof. ∎
