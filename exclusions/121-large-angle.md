# A large principal cosine is necessary

**Theorem 3.48af.** In any positive (10,10,10) realization at least one pair of
reduced context projections has a principal cosine κ satisfying

    κ² > 4/15.

In particular the sum of the three projections on the state complement
has an eigenvalue greater than 1+2/√15. This excludes every spectrum
entirely on or below 3/2 there, independently of the dimension. The
argument works over both fields and needs no low-degree theorem or
enumeration.

Suppose all three pairs have squared cosines at most R=4/15.
Use full context projections A,B,C. Put Ψ=ψψ†, S=2(A+B+C)−3I−3Ψ,
and choose phases with state coefficients s_i=√p_i. For g=g_i in A,
Bg and Cg are orthogonal by triangle freedom. Thus 2Bg+2Cg−g is
a unit vector of state coefficient 3s_i, so δ_i=1−9p_i=‖Sg‖²≥0.
The deficits sum to one per context. Use the actual support or any
triangle-free extension of it.

## Neighbour mass

For either side, say B, let d count the neighbours of i there. Write
p=p_i, δ=δ_i, m for the mass of its B-neighbours, q_B=‖Bg‖² and
z_B=‖BCg‖². The two projections are supported on neighbours and
non-neighbours respectively, both with state coefficient s_i. Hence

    p/m ≤ q_B ≤ p+R(1−p),
    p/(1−m) ≤ z_B ≤ p+R(q_C−p) ≤ p+R²(1−p).                   (1)

The upper bounds are just the assumed norm bounds after removing the
state. Consequently ξ=9m−3 satisfies

    ξ ≤ F(δ) = 6−9(1−δ)/(1−δ+R²(8+δ)).

For δ≤1/10 we must have d=3 or 4. Indeed d≤2 would require
q_B≥9/20, and d≥5 gives ξ≥1 since there are
at most five non-neighbours of mass at most 1/9 each, whereas F(1/10)<1.

## Three neighbours require too much missing mass

We claim that d=3 is impossible in either of the following situations:

* δ≤9/200,
* δ=e, the minimum deficit in all three contexts.

Assume d=3 and write β=3−9m for the three neighbours' total deficit.
By (1),

    β ≤ b(δ)=3−9(1−δ)/(1−δ+R(8+δ)).

We have b(δ)≤9/25 for δ≤1/10. Let X be the sum of the three reverse
values ξ towards A. Since F is increasing and convex, its endpoint
values give F(t)≤4/15+3t on [0,9/25]. Thus X≤4/5+3β.

A partner of i is another A-event. Let P be the total probability
of partners sharing no B-neighbour with i. The three reverse lists
count i three times and every other non-missing event at least once.
Consequently

    9P ≥ 2−2δ−X ≥ 6/5−2δ−3β.                                     (2)

Use the positive contraction
D=R(A−Ψ)−A(B−Ψ)A, with 0≤D≤RI by hypothesis. At a missing partner
j we have D_ji=(1−R)s_i s_j. Also D_ii=p+R(1−p)−q_B. Therefore
D²≤RD gives

    (1−R)²p P ≤ R (D₀(δ)−(1−δ)β/(3(3−β))),
    D₀(δ)=p+R(1−p)−(1−δ)/3 = (2+34δ)/135.                         (3)

For δ≤9/200, substitute (2) in (3). The right side decreases faster
in β than the left, since R/9>(1−R)²/27. Setting β=0 gives

    (1−R)²(1−δ)(6/5−2δ)/81 ≤ R D₀(δ),

already false at δ=9/200 and stronger below it.

Now suppose δ=e≤1/10. Each of the three neighbours has deficit at
most b(e)−2e≤4/25. Indeed b(t)−2t is convex, so it suffices to check
both endpoints. The sharper chord F(t)≤4/15+13t/5 on [0,4/25] gives
X≤4/5+(13/5)(9/25)<9/5. Thus at least one partner is missing.
Every event has probability at least e, since the nine other deficits
in its context sum to at least 9e. Average P≥e with (2) to get

    18P ≥ 6/5+7e−3β.

Since β≥3e, the term subtracted in (3) is at least β/9. As before,
substitution is weakest at the smallest β, now 3e. This yields

    (1−R)²(1−e)(6/5−2e)/18 ≤ R(8R−2−(1−R)e).

This fails even at e=0 and the difference of the left and right sides
increases for e≥0. This proves the claim.

## Four on both sides

For any event of degrees (4,4), write ξ_B,ξ_C for its two values of ξ.
They are the total deficits of the two six-element sets of non-neighbours.
In particular they are nonnegative. From (1),

    q_C ≥ p[1+(9/(6−ξ_B)−1)/R]

and symmetrically for q_B. The remaining squared norm 1−q_B−q_C is
at least (1−δ)/(3−ξ_B−ξ_C). Indeed g−Bg−Cg has state coefficient
−√p and is orthogonal to the two mutually orthogonal sets of neighbours
whose total probability is (6+ξ_B+ξ_C)/9. Summing and taking tangents
of the reciprocals at zero gives, for L=ξ_B+ξ_C,

    1/(1−δ) ≥ 5/9+1/(9R)+(1/9+1/(36R))L,
    L ≤ 4/31 + (144/31)δ/(1−δ).                                  (4)

Take i with δ=e. It has degrees (4,4) by the claim. Its twelve
non-neighbours in B and C have total deficit L. Any three of them
have combined deficit at most

    L−9e ≤ 4/31 + (160/31−9)e ≤ 4/31 < 3·9/200.

Thus at least ten have deficit at most 9/200. Let Y and Z be the sets
of such non-neighbours in B and C. Every one has degrees (4,4), and
by (4) its corresponding L is less than 1/2. There is no edge between
Y and Z. Indeed each such vertex sees A-neighbours of total deficit
more than 1/2, so any two have a common A-neighbour.

Distinct vertices within either set have distinct neighbourhoods in
the opposite context. To see this directly, if y,y′ in B have the
same C-neighbours, then ⟨g_y,(AC+CA)g_y′⟩=0 by triangle freedom.
By expansion B S² B=B+4B(AC+CA)B−9Ψ. Thus
(1−δ_y)(1−δ_y′)≤δ_yδ_y′ by Cauchy, impossible here.

If either set has size six, the other has at least four members and
all of them must see the same four vertices, impossible. Hence both
have size five. Then the five neighbourhoods from Y into C must be
all five four-subsets of C∖Z. Write Δ_Y, Δ_Z for the two sets' total
deficits and suppose Δ_Y≤Δ_Z by symmetry. Summing the deficits of
the omitted C vertices gives, by (4),

    1+4Δ_Z = ∑_{y∈Y} ξ_C(y) ≤ 20/31+5Δ_Y.

Here (144/31)/(1−9/200)<5. This would require Δ_Y≥11/31,
contrary to Δ_Y≤5·9/200. The contradiction proves the theorem.
The eigenvalue consequence uses that the sum of the two reduced
projections has largest eigenvalue 1+κ. ∎

## The spectral gap at the centre

**Corollary 3.48ag.** In any dimension, if S has no eigenvalue of magnitude
strictly between zero and one, the realization spans dimension 19 and
the only nonzero eigenvalues of S are 1 and −1, each simple.
In particular Q=20, with exactly seven common trines by [note 114](114-rank-trines.md).

Indeed the theorem forces S to have a positive eigenvalue. In the
marking of [note 101](101-angle-all.md) this eigenvalue is unmarked, and the sum of the
18 unmarked eigenvalues is nonpositive. Therefore a negative unmarked
eigenvalue is also present. The positive eigenvalue contributes at
least four to ∑s²(3+s)=6. A negative unmarked value is at least −3/2
by note 101, so it contributes at least two under the gap hypothesis.
Equality forces 1 and −1 respectively and no other contributions.
On the span of the events s>−3, so all other eigenvalues vanish.
There are no marked directions since tr S=−3 times the excess dimension
on the state complement. ∎

Run `python -S search/degree30/check_large_angle.py` from the repository root
to verify the scalar comparisons.

## A uniform trade-off between low events and small frame eigenvalues

**Proposition 3.48ah.** For a threshold a>0 define

    R_a = S (1−|S|/a)₊,        ρ_i=‖R_a g_i‖.

Here |S| is the positive square root of S², and positive part is taken
spectrally. For every directed choice of a root i and another context,
write d for the degree towards it. We have

    ∑_{d=2} (1−(1+3/a²)δ_i)₊²/(24(1−δ_i))
      + ∑_{d=1} 4(1−(1+3/(8a²))δ_i)₊²/(15(1−δ_i))
        ≤ ∑_s (3+s)s²(1−|s|/a)₊²/2.                             (5)

The right side sums over individual eigenvalues of S on the state
complement. The left counts each side separately, including both
sides of a low-low row. This is a joint condition on *all* allowed
low patterns in every dimension.

Indeed S−R_a=S f(S) S with ‖f‖≤1/a. For a side with d=1 or 2 and
total neighbour deficit Δ, summing the edge identity S_ji=⟨g_j,g_i⟩−3√(p_i p_j) over neighbours with
weights √p_j gives √p_i(1−3m), where 9m=d−Δ. By Cauchy the norm
of the corresponding Sg_i coordinates is at least
(3−d+Δ)√(1−δ_i)/(3√(d−Δ)). The coordinates of (S−R_a)g_i cost
at most √(δ_iΔ)/a by Cauchy at each partner. Hence their difference
bounds the norm of the corresponding R_a g_i coordinates below.

To simplify, write z=d(3−d)/(6−d), c=(3−d)/√(3d(6−d)).
By convexity and the tangent at Δ=z,

    (3−d+Δ)/(3√(d−Δ)) ≥ c(1+Δ/z).

Minimizing this last line times √(1−δ_i) minus √(δ_iΔ)/a over √Δ
gives c[1−(1+z/(4a²c²))δ_i]/√(1−δ_i). Take positive parts and
square. The two sets of neighbour coordinates are mutually orthogonal
by triangle freedom. Thus both costs together are at most ρ_i².
Finally ∑ρ_i²=tr((A+B+C)R_a²) by summing over the thirty events.
This yields (5). In particular if all nonzero eigenvalues of S have
magnitude at least a then each low event individually obeys

    δ_i ≥ a²/(a²+3) for d=2,      δ_i ≥ 8a²/(8a²+3) for d=1.

At rank two in dimension 19 we can use a=1 by note 114. Each low
event then costs at least 1/4 of its context's deficit, or 8/11
for a singleton. In particular there are at most three distinct low
events per context *counting both directions together*, since other
deficits are strictly positive. An [integer certificate](127-rank-two.md) now excludes rank two.


### All entries, including high degrees

The same trade-off holds for any partition of the ordered pairs of
events into classes K. Use all thirty by thirty entries, including
the diagonal, and write

    J_K=∑_K |⟨g_j,Sg_i⟩|²,         H_K=∑_K δ_i δ_j.

Then

    ∑_K (√J_K−√H_K/a)₊² ≤ ∑_s (3+s)² s²(1−|s|/a)₊² / 4.

Indeed |⟨g_j,(S−R_a)g_i⟩|≤√(δ_iδ_j)/a as above. Apply the triangle
inequality to the entries on each K. The sum of the squared entries
of R_a is tr(F R_a F R_a), with F the sum of all three projections,
giving the indicated factor. This version allows the support and
the signs of the frame spectrum to constrain each other even when
the low rows carry large deficits.
