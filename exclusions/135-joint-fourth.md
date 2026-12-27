# The fourth moment, the angle cost and the marked dimensions

**Theorem 3.48bb.** In every positive (10,10,10) realization over either field write
x=Q−20, T=τ(E²)=1/2+x, R=τ(E³)=−3x/2 and A=τ(E⁴). Keep the corrected
trace convention of [note 101](101-angle-all.md), subtracting the
value at −3/2 for each extra dimension in the E convention. Mark the
eigenvalues −v_j of E beyond its eighteen largest. Set

    Δ=∑ (9/4−v_j²).

Then in every dimension

    640 A + 40 D + 480 Δ ≤ 135 + 464x.                              (1)

Equivalently in the variables of [note 102](102-coupled-angles.md),

    680 D + 1280 C + 816 Q + 480 Δ ≤ 28775.

Indeed A=D+2C+2x−77/4 by the fourth trace identity. The projection
example of [note 100](100-angle-sharp.md) at x=0, D=11/8 and A=1/8
attains equality for the spectral assumptions. The point with
(Q,D,A)=(20.075138,1.120828,.202462) would violate (1) by at least
4.544768. All decimals below are exact.

Use O=∑ ‖P E(I−P)‖²_F over the three reduced projections. Since
D=3T−A−2O by [notes 99](99-angle-budget.md) and [101](101-angle-all.md),
our target is

    15 A − 2 O ≤ 15/8 + 8.6x − 12Δ.                                (2)

## Preliminary estimates

The reduced frame sum has at most eighteen eigenvalues above one.
Indeed any subspace of dimension nineteen contains a unit vector
orthogonal to two prescribed context ranges of dimension nine,
and the remaining projection costs at most one on that vector.
Consequently **every marked v_j is at least 1/2**. In the spectral
tables using S=2E, the marked positions thus satisfy 0≤3+s≤2.
Zero padding of the event space by unused directions is harmless.

For the unmarked eigenvalues y of E we have −3/4≤y_i≤11/20 by
[notes 101](101-angle-all.md) and [106](106-spread.md). Hence

    R ≤ (11/20)(T+Δ)+(9/4)Δ,     A ≤ (9/16)T−(27/16)Δ.

Use ∑ y_i²=T+Δ, the cubic correction
(27/8−v_j³)≤(9/4)(9/4−v_j²), and the fourth correction
(81/16−v_j⁴)≥(9/4)(9/4−v_j²). If T≤0 then
2.8Δ≥.75−2.05T, giving 13.3125Δ≥2.425−.1625T. Thus (2)
already follows by the bound on A and O≥0.

## Compression for T>0

Write E₀ for the restriction to the top eighteen positions and
Y_i for the compressions of the three projections. Enlarge each
Y_i to a rank-nine projection Pᵢ′=Y_i+J_i there, with J_i≥0, as
in note 101. Thus

    E′=∑ Pᵢ′−3I/2=E₀+J,     J=∑ J_i≥0,   tr J=e=∑(3/2−v_j).

Write u=tr E′², r=tr E′³. We claim

    T ≤ u ≤ min(1,T+8Δ/5),      0 ≤ R−r ≤ 9Δ/4,
    A ≤ tr E′⁴ − (113/40)Δ.

The spectral budget ∑(3/2+s)s²=3/4 in E units gives T+Δ≤1.
Each v_j²≥5/4 since Δ≤1, so e≤2Δ/5. As in
[note 131](131-four-values.md), the ordered unmarked eigenvalues
increase by a total of e and the new magnitudes are bounded by one.
Their squared sum increases by at most (11/10+e)e≤1.5e and
can decrease by at most 1.5e. The budget improves ∑ y_i² to
1−(5/3)e or less, since the marked eigenvalues cost at least
(5/4)e. This proves u≤1. The cubic sum increases by at most 3e,
covered by the cubic correction which is at least 3e. The fourth
sum can decrease by at most 4(3/4)³e≤(27/40)Δ and the marked
correction subtracts at least (7/2)Δ.

By [Theorem 3.48au](131-four-values.md) we therefore have

    |r| ≤ u√(u/3),       A ≤ u²/2 + r²/(4u) − (113/40)Δ.            (3)

## Higher overlap

Suppose 0<x≤1/4. The estimates just proved give

    A ≤ 1/8 + x[1/2 + x/2 + 9x/(16(1/2+x))] − .8Δ.

Indeed replacing u²/2 by T²/2 in (3) costs at most
(1+3/4)(8/5)Δ/2=1.4Δ. Since |r|≤.6u and |R|≤T/2,
replacing r²/(4u) by R²/(4T) costs at most (1.1)(9/16)Δ.

For each pair let q=∑(κ−1/2)², h=T/2−q, and w=√(2q).
By [notes 106](106-spread.md) and [108](108-commutator-spread.md),
for the opposite projection P we have

    x ≤ 2wh = w(1/2+x−w²),    O_P ≥ x/2 + h³/(1−2h).

In particular 0<w<1/√2. Let W be the largest root in [0,1/√2]
of x(1−W)=W(1/2−W²). This root is at least w by continuity and
at least 1/2 by evaluating the inequality at 1/2. Hence h≥x/(2W)
for all three pairs. Substituting these estimates in (2) leaves

    15[1/2 + x/2 + 9x/(16(1/2+x))] ≤ 11.6 + 3x²/[4W²(W−x)].

For a short comparison, let F(x) be the right side minus the left.
The map

    x = f(W) = W(1/2−W²)/(1−W) = W²+W+1/2−1/[2(1−W)]

is decreasing and concave on [1/2,1/√2], since f′(1/2)=0 and
f″(W)=2−(1−W)⁻³<0. Hence its inverse W(x) is also decreasing and
concave. The product x² W⁻² (W−x)⁻¹ is convex because each factor
is nonnegative, nondecreasing and convex. The remaining nonlinear
term of F is a negative multiple of x/(1/2+x), also convex.

Use the tangent at W₀=11/20, x₀=f(W₀)=869/3600. Direct substitution
gives F(x₀)>1/100 and −1.1<F′(x₀)<0, using W′(x₀)=−810/299.
Thus on the entire interval

    F(x) ≥ F(x₀)+F′(x₀)(x−x₀) > .01−1.1·31/3600 > 0.

## Lower overlap

Now let y=−x≥0, z=y−1.6Δ. If z≤0 then |r|≤2.4Δ since
0≤R≤2.4Δ. In (3) we have r²/(4u)≤.6Δ and
u²/2−1/8≤(3/4)(1.6Δ−y), since u≤1 and u−1/2≤1.6Δ−y.
Thus A≤1/8−.75y−1.025Δ. This gives (2) by O≥0.

Suppose z>0. Here u≤.5−z and r≥1.5z. Thus z<.1 since at z=.1
the cubic bound |r|≤u√(u/3) would give r<.15. We obtain

    A ≤ 1/8 − z/2 + 1.90625z² − 2Δ.                               (4)

Indeed replacing r by 1.5z in (3) costs at most .6Δ since r≤u/2
and r−1.5z≤2.4Δ. Increasing u to .5−z after this only increases
the upper bound since the partial derivative of u²/2+(1.5z)²/(4u)
is positive by (1.5z)²≤u³/3. Expand the result and use
1/2+9/[16(.5−z)]≤1.90625.

### Reversing the sign on eighteen positions

Compute O′ on the enlarged projections. Complement all three
within the eighteen-dimensional space. This changes E′ to
−E′ and preserves O′. For each pair of complemented projections
write m for its least principal cosine, q for the squared spread
from 1/2 as above, and h=u/2−q. The block calculations of notes
106 and 108 in the equal-dimensional case give

    r/3 ≤ h√(2q),       O′_P − r/3 ≥ h(2m−h).                      (5)

For clarity these two steps use no spectral budget on the enlarged
system. In the notation of note 108 there are no extra positions,
a=tr(KA₀), b=tr(KR₀) and h=a+b for the two positive contractions
in the diagonal blocks. If t=tr A₀=tr R₀ then
tr(BKB†K)≥(m−a)b by B†B=R₀−R₀² and a≥mt. The remaining terms
are bounded below by 2ma−a²−b² as there. This yields h(2m−h).
For the spread estimate couple the two diagonals of A₀,R₀, of
equal sum t. Their entries weighted by κ sum together to h, and
the difference weighted by κ² gives r/3 up to sign. Thus
r/3≤h√(2q), by the bound on the spread of κ.

Since q≥(m−1/2)², we have h≤m−z/2. Also

    h ≥ z/(2√(.5−z−2h)) ≥ (z/√2)(1+z+2h) ≥ z(.707+1.7z).

For the last step use h≥z/√2. Consequently for every pair
h(2m−h)≥h(h+z)≥z²(1.2+4z).

### Returning to the original projections

For K_i=[E₀,Y_i], Kᵢ′=[E′,Pᵢ′], we have

    O ≥ (1/2)∑ ‖K_i‖²_F,      O′=(1/2)∑ ‖Kᵢ′‖²_F.

Indeed the first compressions are the corresponding blocks of the
original commutators since E preserves the unmarked subspace.
Both commutators have operator norm at most one by subtracting
I/2 from the positive contractions in them. Also

    ‖Kᵢ′−K_i‖₁ = ‖[J,Pᵢ′]+[E₀,J_i]‖₁ ≤ e + 2 tr J_i,

where the norm is trace norm. By trace duality,

    O′−O ≤ ∑ ‖Kᵢ′−K_i‖₁ ≤ 5e ≤ 2Δ.

Combining, O≥1.5z+3z²(1.2+4z)−2Δ. Together with (4) this implies

    15A−2O ≤ 15/8 − 10.5z + 21.39375 z² − 24 z³ − 26Δ
            ≤ 15/8 − 8.6z − 26Δ.

Indeed z(21.39375−24z) increases up to .1 and is below 1.9 there.
Since y=z+1.6Δ this proves (2). ∎

## Coefficients and a stronger support bound for the marked list

The integer row in `joint_fourth.py` uses
4Δ=6U₁−U₂ for the power sums U of the numbers 3+s on marked
positions of S. Without those positions one may simply use Δ=0
in dimension nineteen, or discard the nonnegative term 480Δ in
any dimension. The optional exact checker runs with

    python -S search/degree30/check_joint_fourth_strong.py

There is a stronger version of the marked support observation above.
Order the marked s values decreasingly and the nine principal cosines
of any one pair increasingly. Then

    3+s_j ≤ 2(1−κ_j).

Indeed adding the omitted projection to the chosen pair is a positive
rank-nine update. The (18+j)-th largest eigenvalue of the sum can be
at most the (9+j)-th largest of the pair, namely 1−κ_j. This also
holds with zeros appended to the frame sum, and in particular the
interval [0,2] suffices for every marked measure in `sign_kernel.py`.
