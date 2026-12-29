# A uniform gap from rigid probabilities

**Theorem 3.2a.** In any positive three-context GHZ realization with
two ten-event contexts B,C, every event x in the remaining context A
satisfies

    1−9p_x > 1/10000,       equivalently p_x < 1111/10000.

There is no bound on the size of A or the dimension. In particular
this applies to **all thirty events** in (10,10,10), over ℝ or ℂ.
It makes the compactness argument after [Theorem 3.1](01-basic-bounds.md)
quantitative in this setting. All decimals below are exact.

## Two estimates for one row

Take phases with ⟨ψ,g_i⟩=s_i=√p_i. Use the context letters for the
projections and write Ψ=ψψ†, S=2(A+B+C)−3I−3Ψ. By
[Lemma 1.1](01-basic-bounds.md) and [Lemma 3.3](06-near-rigidity.md),

    δ_i = 1−9p_i = ‖S g_i‖²,                  ‖S‖ ≤ 3,
    ⟨g_j,S g_i⟩ = ⟨g_j,g_i⟩−3s_i s_j        on any edge ij.         (1)

Use any triangle-free extension of the support. Let m be the sum of
probabilities on the B-neighbours of x, q=‖B g_x‖² and ξ=9m−3. Then

    q ≥ p_x/m,        1 ≥ q+4p_x/(1−m),        ξ² ≤ (18+3ξ)δ_x.      (2)

Indeed B g_x and BC g_x have disjoint support, on neighbours and
non-neighbours, with state coefficients s_x. Also
q+4‖BC g_x‖² = 9p_x+‖BS g_x‖² ≤ 1 by (1). Cauchy and rearrangement
give (2), which holds for any choice of root and target.

Suppose e=δ_x≤.0001. Then |ξ|<.043 and q<.34 on each side.
The ten numbers 9p_i in B are at most one and sum to nine, so x has
three or four neighbours. The three neighbours in the first case
or the six non-neighbours in the second case have **total** deficit
less than .043. The same holds for C.

## Three neighbours force too much mass to be missing

Suppose x has three neighbours v in B, of total deficit Δ<.043.
Write m_v for their reverse neighbourhood masses in A, ξ_v=9m_v−3
and X=∑ ξ_v. Cauchy in (2) gives

    X² ≤ (54+3X)Δ,       so X<1.6.

Let L comprise the other events in A sharing no B-neighbour with x.
Write P for their total probability and Π_L for their projection.
The three reverse lists count x three times and every event outside
L at least once. Thus

    X ≥ 2−2e−9P > 1.99−9P,        P > .044.                          (3)

Charge two **disjoint sets of coordinates** to the budget
Δ=∑‖Sg_v‖². On the A-neighbours of v the entries in (1), summed
with weights s_j, give s_v(1−3m_v). Hence these coordinates cost at least

    ∑ p_v ξ_v²/(9m_v) ≥ (1−Δ)X²/(9(9+X)) ≥ X²/100.

Here we used 9p_v≥1−Δ and Cauchy on the three masses. No event of L
was used in this estimate.

For the coordinates in L, use Cauchy on the expansion of B g_x in
its three events. They cost at least ‖Π_L S B g_x‖²/q. The identity

    A(SB+BS)A = A S² A/2 + 2ABA − A/2 − 3Ψ/2

follows by expansion, or from [note 107](107-pair-gap.md). But
Π_L B g_x=0. Project this identity onto L after applying it to g_x.
By (1),

    ‖Π_L S B g_x‖ ≥ (3/2)s_x √P − (1+3/2)√e
                    > (.499−.025/.209)√P.

Here √P>.209 by (3). Since q<.34, this second cost exceeds .42P.
Therefore by (3) and X²≥3X−2.25,

    Δ > X²/100 + .42P > .0372 + .15P > .043,

a contradiction. The same argument applies towards C.

## Four on both sides force a half-integer

Write B₀ and C₀ for the two sets of six non-neighbours of x. Put
c=∑_{z∈C₀} s_z g_z. On the four other C coordinates the vector

    η = C g_x − 3s_x(ψ−c)

has the entries of S g_x by (1), and it vanishes on C₀. Thus
‖η‖≤√e. For y in B₀ one has ⟨g_y,S g_x⟩=2⟨g_y,C g_x⟩−3s_x s_y.
Consequently

    r_y = ⟨g_y,c⟩ − s_y/2 = ⟨g_y,η−S g_x/2⟩/(3s_x),
    ‖r‖₂ ≤ (3/2)√(e/(1−e)) < .016.                                  (4)

Let w_y be the mass in units of 9p of the C₀-neighbours of y.
Expanding c on the actual contacts and using (1) gives

    s_y(1/2−w_y/3) + r_y = ∑_{z∈C₀, z∼y} s_z ⟨g_y,S g_z⟩.             (5)

The number w_y is within .043 of its integer count from below.
Multiply (5) by a_y=min(1,√(2/w_y)), taking one at zero. Then

    a_y |3/2−w_y| ≥ .5−.043.

Indeed w_y≤1 or w_y≥2−.043, and above two the scaled difference
increases. The norm on B₀ of the scaled first term in (5) is therefore

    ≥ √((6−.043)/9) · (.5−.043)/3 > .12.

Yet by Cauchy the scaled right side has squared norm at most
∑_{y∈B₀} (2/9) ‖S g_y‖² < .01. Together with (4) this is impossible. ∎

The [optional checker](../search/degree30/check_rigidity.py) verifies
the scalar comparisons using rational arithmetic. The argument uses no
lower probability bound, graph enumeration or low-degree theorem.
