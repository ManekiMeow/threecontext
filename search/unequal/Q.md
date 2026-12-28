# A lower overlap bound from distances between lists

In any positive realization with two tens and a third context of size 11,

    Q > 18 + 3/250,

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

Put t=3/2000 and suppose Q≤18+8t. For either order A,B of the tens
write A,B,C for the state-reduced projections, E=A+B+C−3I/2 on the
state complement and zero on the state. By (1)–(3) of note 105,

    ‖A E B‖²_F ≤ t,      ‖A B‖op ≤ (1+2√t)/2,
    ∑_{i∈A} p_i φ(m_i) ≤ t,      φ(m)=(1−3m)²/(4m(1−m)).   (1)

Here m_i is the probability mass of the B-neighbors of i. The third
bound sums the squared norms in (3) over a full event basis of A.
In particular, writing δ_i=1−9p_i, ρ_i=|3−9m_i|,

    ∑_{i∈A}(1−δ_i)ρ_i² ≤ 81t.                               (2)

Select an event x of smallest probability among the twenty and put
ε=9p_x. Assume ε≤16/25, with x in A. By
[note 19](../../exclusions/19-small-probabilities.md) ε>9/200.
All other nine A-events together have deficit ε.
A B-column meeting five or more of these nine would have m≥(5−ε)/9,
so (1) gives

    t≥ε(2−ε)²/81≥(9/200)(2−9/200)²/81>t,

using monotonicity up to ε=2/3. Each column meeting four has
m≥(4−ε)/9 and φ(m)≥9(1−ε)²/80. Two such columns have combined
probability at least 1/9, impossible since (1−16/25)²/80>t.

Thus at least four pairs of the nine have no common B-neighbor.
Indeed the maximum witness count is 33. At 33 with no repetitions,
all four points on the unique four-set have odd numbers of partners,
so each misses one of the other five. Now use (5)–(7) of note 105
with four missing pairs, on the matrix K=AEB A+ABE A. This gives

    (1+2√t)√t ≥ ‖K‖_F ≥ (4/3−8ε/5)/√32,

impossible since the left side is below .043 and the right side is
above .054 for ε≤16/25. Hence 1−δ_i>16/25 throughout the tens.

## A two-sided distance test

By (2) all degrees between the tens are three or four. Indeed a
degree below three or above four gives ρ_i≥1 by the probability cap
and ∑δ=1 on the opposite side. Let H be the set of degree-four rows
in A, and let N_j be the A-neighbors of each B-column j. Put
D_j=N_j △ H. Then

    ρ_i = ∑_{j: i∈D_j} δ_j.                                 (3)

For degree three the error is the deficit on neighbors and for degree
four it is the deficit on non-neighbors. Distinct columns have distinct
lists. Otherwise merging the two corresponding events by adding their
state-weighted vectors preserves triangle freedom, giving a nine-event
context alongside a ten and an eleven, which is impossible by the
[nine-event bound](../audit30/input/inputs.md).

For nonnegative row weights w_i≤1, Cauchy applied to (2)–(3) gives

    (∑_j δ_j ∑_{i∈D_j}w_i)²
      ≤ 81t ∑_i w_i²/(1−δ_i)
      ≤ 81t (∑_i w_i²+25/16).                              (4)

Here the error term uses ∑δ_i=1. First suppose every D_j is nonempty.
At most five rows occur as singletons D_j. Indeed a singleton obtained
by deleting from H requires |H|=4 or 5. Addition requires |H|=2 or 3,
and at most four columns can contain H by the row degree bound. Give
the singleton rows weight one and all others weight 1/2. Then (4)
gives 1≤81t(25/4+25/16)<1.

It remains that some D_j is empty. If another D_k is a singleton,
the reverse masses satisfy |9m_j−9m_k|>16/25 since the two lists
differ by just one event. By (2) in the reverse direction,

    81t ≥ (16/25)(ρ_j²+ρ_k²) > (16/25)³/2,

which fails. Thus every other D_k has size at least two. Set all w_i=1
in (4). The left side is at least 4(1−δ_j)²>4(16/25)² and the right
side is at most 81t(10+25/16)<4(16/25)². This finishes the proof.
