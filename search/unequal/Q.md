# A lower overlap bound from distances between lists

In any positive realization with two tens and an arbitrary third context,

    Q > 18 + 1/36,

where Q sums the squared Frobenius overlaps of the six ordered pairs. If a
side degree at most two occurs between the tens, then **Q > 18 + 17/200**.
The result holds for arbitrary probabilities and in every dimension over
either field.

The second claim is exactly the argument of [note 105](../../exclusions/105-overlap-range.md)
with the constants in the first paragraph of [note 142](../../exclusions/142-marked-cap.md).
Its only use of a third ten is to guarantee a low event. All the counts
in the proof after that step concern the two tens. The first claim needs
no low event. Work on the actual support or a triangle-free extension.

## A floor conditional on small Q

Put t=1/288 and suppose Q≤18+8t. For either order A,B of the tens
write A,B,C for the state-reduced projections, E=A+B+C−3I/2 on the
state complement and zero on the state. By (1)–(3) of note 105,

    ‖A E B‖²_F ≤ t,      ‖A B‖op ≤ (1+2√t)/2,
    ∑_{i∈A} p_i φ(m_i) ≤ t,      φ(m)=(1−3m)²/(4m(1−m)).   (1)

Here m_i is the probability mass of the B-neighbors of i. The third
bound sums the squared norms in (3) over a full event basis of A.
In particular, writing δ_i=1−9p_i, ρ_i=|3−9m_i|,

    ∑_{i∈A}(1−δ_i)ρ_i² ≤ 81t.                               (2)

Select any event x among the twenty and put ε=9p_x. Assume ε≤9/20,
with x in A. All other nine A-events together have deficit ε.
Each B-column meeting at least four of these nine has m≥(4−ε)/9,
so two such columns with combined probability at least 1/9 would give

    t≥φ((4−9/20)/9)/9>t.

Use (5)–(7) of note 105 on the matrix K=AEBA+ABEA. These give

    ‖K‖_F≤(1+2√t)√t<.066,

and for l=4,9 missing unordered pairs of the nine,

    ‖K‖_F≥(l/3−λ ε/2)/√(8l),   λ=16/5,11/2 respectively.

If all columns meet at most four, at least four such pairs are missing.
Indeed the maximum witness count is 33. At 33 with no repetitions,
all four points on the unique four-set have odd numbers of partners,
so each misses one of the other five. Hence ‖K‖_F>.08, impossible.

If one column b meets five or more, subtract its contribution
Π_A g_b g_b† Π_A from K, writing Π_A for the full projection.
As in the last case in note 105, the remaining columns witness at
most 27 pairs, and the same off-diagonal bound applies to the new
matrix with l=9. Its norm thus exceeds .17. But the subtracted
column contribution has norm

    q_b≤4t+p_b (5−9m)/(1−m)≤4t[1+ε(5−ε)/(2−ε)²]<.04.

Here m≥(5−ε)/9 and the first inequality is derived in note 105 from
(1) alone. For the second use p_b φ(m)≤t when 5−9m is positive,
then substitute the lower bound on m in 4m(5−9m)/(3m−1)². This
contradicts the triangle inequality. Hence 1−δ_i>a=9/20 throughout
the tens.

## A weighted count of all missing pairs

All degrees between the tens are three or four. Indeed a degree below
three or above four gives ρ_i≥1 by the probability cap and ∑δ=1 on
the opposite side, contradicting (2). Let k be the number of degree-four
events on either side, the same by edge counting. Call these events high.
Distinct rows have distinct lists. Otherwise merging the two corresponding
events by adding their state-weighted vectors preserves triangle freedom,
giving a nine-event context alongside a ten, impossible by
the [nine-event bound](../audit30/input/inputs.md).

Write S for the total deficit of the high A-events. For each B-column
j set D_j=∑_{i∼j}δ_i, so that ρ_j=D_j for degree three and ρ_j=1−D_j
for degree four. Put V=∑_{j high}ρ_j. By Cauchy and (2),

    V²≤81t(k+1/a),

using ∑_{j high}1/(1−δ_j)≤k+1/a. Also ∑_j D_j=3+S, giving
V≥k−3−S≥k−4. Thus k≤5.

We can now raise a to 11/20. Otherwise some A-event x has
ε=9p_x≤11/20. A column is mismatched if it has degree three and
meets x, or degree four and misses x. Each mismatch has ρ_j≥δ_x≥.45,
so there are at most two, by (2) and the total weight of any three
columns being at least two in units of 9p. At least two degree-four
columns must miss x. Indeed if at most one does so, on the other
nine A-events the four-missing-pairs argument above still gives
‖K‖_F≥(4/3−8ε/5)/√32>.08. Thus x meets only high columns and
k=deg(x)+2. Necessarily k=5 and x has degree three. But S≤ε≤.55
then gives V≥2−.55=1.45 while V²≤81t(5+20/9)<1.45². This proves
the improved floor, so we use a=11/20 henceforth.

For an unordered pair of rows i,l in A write h for its number of
common columns and s=δ_i+δ_l. Two counts, each over all 45 pairs, give

    ∑(1−h)=15−3k,       ∑(1−h)s=3−k+V−2S.                    (3)

Indeed ∑ h=30+3k, ∑ s=9, and ∑ hs=∑_j (deg(j)−1)D_j
=2(3+S)+k−V.

Put c=2 and b=9/10. On a missing pair h=0, (5) of note 105 gives

    12|K_il|≥√((1−δ_i)(1−δ_l))−3√(δ_iδ_l)≥1−cs.

For fixed s, √(1−s+x)−3√x decreases in x, so its minimum
on 0≤x≤s²/4 is 1−2s. Use x=δ_iδ_l. The tangent at 1/5 to
the square of the positive part gives (1−cs)₊²≥2(b−cs)/5.
Thus the signed sum on missing pairs satisfies

    L=∑_{h=0}(b−cs)≤180‖K‖_F²<.79,                          (4)

counting both matrix orientations.

## Controlling repeated witnesses

Since 0≤δ_i≤9/20 and ∑δ_i=1,

    ∑_{i<l}(cs−b)₊ ≤ 1.30.

Indeed the left side is convex. Every vertex of the capped simplex
permutes (.45,.45,.10,0,...,0), giving .90+2(.20).
Each single row i also satisfies

    ∑_{l≠i}(cs−b)₊ ≤ 2c δ_i.

With δ_i fixed, the same convexity argument on the other nine positions
leaves at most two nonzero contributions. If three deficits are positive,
the smallest is .10−δ_i and contributes zero. Each contribution is at
most cδ_i since .45c≤b.

The distinct lists imply h≤3, with h=3 possible only if at least
one endpoint is high. Thus in passing from ∑(1−h)(b−cs) to L,
one can lose at most 1.30 from the first extra witness per pair, and
at most min(1.30,2cS) from the second. Hence (3) gives

    L≥b(15−3k)+c(k−3−V+2S)−1.30−min(1.30,2cS).

For k≤4 use the bound 2cS and V<1.28 to get
L≥3b+c(1−1.28)−1.30>.79. For k=5 use 1.30, V<1.39 and
S≥2−V>.61, giving L≥3c(.61)−2.60>.79. Both contradict (4).
This completes the proof.

## A sharper bound for complete rectangles

For any two sets of events in different contexts with every cross
edge present, let their probability masses be u and v. Then

    √[uv/((1−u)(1−v))] ≤ 1/4 + √((Q−18)/8)/2.

Indeed on the state complement

    2ACB = AEB + A(C−I/2)B,

so ‖ACB‖op ≤ 1/4 + ‖AEB‖_F/2, by the projection identity. On full
projections the cross block through the other context vanishes by
triangle freedom. Thus the product of ACB against the two centered
weighted sums is −uv, and the squared norms of the sums are u(1−u)
and v(1−v). Apply (1) with t=(Q−18)/8 and permute the contexts as needed.
In particular a complete three-by-three block between the tens gives
u,v≥2/9, hence Q≥18+2/49.
