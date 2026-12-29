# Two near-rigid rows and an unconditional commutator alternative

**Theorem 3.48bf.** For any positive three-context GHZ realization over either field, if
B,C each have size ten and i,j are distinct events in A then

    δ_i+δ_j > .0018,         δ_i=1−9p_i.                            (1)

This improves the pair consequence .001 of [note 128](128-discrepancy.md).
Use [note 112](112-signed-paths.md)'s commutator cost
R=∑_A R_A, where R_A=‖A(BC−CB)A‖²_F for the three full projections.
In (10,10,10) we have

    R > .00000729

whenever even one ordered three-edge transfer between distinct events
in the same context vanishes. In particular at or below this value of
R every ordered pair of distinct events in a context has a three-edge
path in each order of the other two contexts. All six neighborhood
families are then antichains and there is no singleton. These conclusions
also hold for triangle-free extensions with edges of zero overlap.

## The integer obstruction

Use positive state coefficients s_i=√p_i and the full projections in
S=2(A+B+C)−3I−3Ψ, Ψ=ψψ†. As in note 116, Sψ=0, ‖Si‖²=δ_i, and
on every edge iy one has ⟨y,i⟩=3s_i s_y+⟨y,Si⟩. Here event names
also stand for their unit vectors. Assume δ_i+δ_j≤.0018. All decimal
bounds below are exact.

For each of i,j write ξ_B,ξ_C for the two neighborhood masses in
units of 9p, each minus three. For k=1 or 2 choose any k of the
two neighborhoods and let ξ be the sum of their ξ values. Their
union is orthonormal by triangle freedom. If a is the projection
of ψ onto this union then ‖a‖²=m=(3k+ξ)/9 and for the chosen row i,

    ⟨a,Si⟩=k s_i−3m s_i=−s_i ξ/3.

Here the sum of s_y⟨y,i⟩ over each whole side equals s_i. Since
Si⊥ψ, p_i ξ²/9≤δ_i m(1−m). Substitution gives

    ξ²≤δ_i(18+(9−6k)ξ),         |ξ|≤4.31√δ_i.

The latter follows by 4.31²>18+3·4.31·√.0018. Taking the subset
of positive deviations, and separately the subset of negative
deviations, bounds each of these two totals in absolute value by
4.31√δ_i. These statements also hold for row j.

Each neighborhood has size three or four, since the total deficit
on its target context is one and |ξ_B|,|ξ_C|<.19. For a three-set
the deficit on the set equals −ξ_B or −ξ_C. For a four-set the
deficit on the complement equals ξ_B or ξ_C.

Let T be the union over B and C of the two rows' common neighbors,
and w its mass in units of 9p. Then w lies within .26 of an integer.
Indeed on a side with a three-set, the intersection mass equals its
cardinality minus a nonnegative error bounded by the deficit on a
three-set. On a side with two four-sets, it equals its cardinality
minus one plus a nonnegative error bounded by the sum of the two
complement deficits. Thus the sum of positive errors, and separately
the absolute sum of negative errors, is at most

    4.31(√δ_i+√δ_j) ≤ 4.31·.06 < .26.                              (2)

On the other hand, let Π be the projection onto T and b=Πψ.
Set d_i=3s_i. Then ‖b‖²=w/9, Πi=d_i b+ΠSi, and likewise for j.
Since T is orthonormal and every non-common coordinate contributes
zero to the corresponding matrix entry of B or C,

    ⟨Πi,Πj⟩=⟨i,(B+C)j⟩=⟨i,Sj⟩/2+3s_i s_j/2.

Expanding and splitting the S term equally gives the exact identity

    d_i d_j(w−3/2)/9
      = ⟨i/4−d_i b,Sj⟩+⟨Si,j/4−d_j b⟩−⟨Si,ΠSj⟩.

In particular

    ‖i/4−d_i b‖² = 1/16+d_i²w/18−d_i Re⟨Si,b⟩/2
                  ≤ 1/16+w/18+√(.0018w)/6.

Thus d_i d_j≥.998, √(δ_iδ_j)≤.0009 and Cauchy give

    .998 |w−3/2| ≤ 9(.06√(1/16+w/18+√(.0018w)/6)+.0009).          (3)

At w=1.74 the right side is below .231 and the left is above .239.
The right side is increasing and concave on w≥0, with its ratio to w
decreasing on w>0. Thus (3) fails for w≤1.26 and for w≥1.74.
This contradicts (2), proving (1).

## Cost of a vanishing ordered transfer

Here take all three sizes ten. In the full A basis write M=ABCA,
J=M−M†. If M_ij=0 for i≠j, use H=A S² A=A+4(M+M†)−9Ψ.
Positivity and H_ii=δ_i give

    4|J_ij| ≥ √((1−δ_i)(1−δ_j))−√(δ_iδ_j) ≥ η=1−δ_i−δ_j.

The last step uses that the sum of the two radicals is at most one
by Cauchy. By (1) on four disjoint pairs of the eight remaining
events, η>.0072.

We also have Jψ=0. Thus ‖J‖²_F≥2|J_ij|²/(1−p_i−p_j) if J_ij
is real. For arbitrary complex J_ij the same bound holds with
|Re J_ij| in place of |J_ij|. Indeed its real part in this event basis
is a real skew matrix killing s. Restrict its two inputs to the
orthogonal complement of s. Their squared area is 1−p_i−p_j, and
a real skew form in an orthonormal basis has Frobenius norm at least
√2 times any entry. In fact −4 Re J_ij=9s_i s_j+Re H_ij≥η whenever M_ij=0. Hence

    R≥‖J‖²_F ≥ 9η²/[8(8−η)] > 9·.0072²/64 = .00000729.

If a B neighborhood is contained in another, the corresponding
transfer vanishes by triangle freedom. Similarly for C. A singleton
with an antichain on the same side forces an isolated edge between
the two contexts. Projecting the state in both directions across this
edge gives overlap modulus one, making the rays identical. They have
a common neighbor in the third context by positivity, contradicting
triangle freedom. This proves the claimed alternative.

## A matching and a clique cost for missing transfers

**Theorem 3.48bg.** If R_A≤3/40 then in A all vanishing ordered transfers
between distinct events are incident to one common event, if there
are any. More generally, if m chosen unordered pairs in A each lose
one order and their graph has maximum degree d, then for d<m,

    R_A=‖J‖²_F ≥ ∑_{ij chosen} (1−δ_i−δ_j)²/8 ≥ (m−d)²/(8m).

Indeed both orders cannot vanish on a pair by the bound for J_ij.
The first inequality counts disjoint matrix entries, and the second
uses ∑_i degree(i)δ_i≤d and Cauchy. It is strict if any degree is
less than d, by strict positivity of all deficits. The following two improvements give the star result.

**Matchings.** For vertex-disjoint pairs the previous area estimate
can be summed without loss. Indeed represent K=Re J by its coordinates
K_ij for i<j in the exterior square, of squared norm ‖K‖²_F/2.
Write P for the projection onto s⊥. Since Ks=0, each coordinate is
the inner product with P e_i ∧ P e_j. Two such vectors for disjoint
pairs are orthogonal. Their inner product is a two-by-two minor of
I−ssᵀ with disjoint row and column sets, hence zero. Therefore for
a matching of m chosen pairs, with η_ij=1−δ_i−δ_j,

    R_A ≥ (9/8) ∑ η_ij²/(8−η_ij)
        ≥ (9m/8) t²/(8−t),     t=(m−1)/m.

Here ∑η_ij≥m−1 and the function is increasing and convex. For two
disjoint pairs we have ∑η_ij>1 by strict positivity of the other
six deficits, so R_A>3/40.

**Cliques.** Suppose a set of k≥2 events loses one order on every
pair. On those positions G=9ssᵀ+H is positive semidefinite with
unit diagonal. Its largest eigenvalue is at least 9∑ p_i≥k−1.
Its trace is k, so tr G²≥(k−1)²+1/(k−1) by Cauchy. Every off-diagonal
entry has magnitude 4|J_ij|. Hence

    R_A ≥ (tr G²−k)/16 ≥ k(k−2)²/[16(k−1)].

A triangle costs at least 3/32. An intersecting family of pairs
without a triangle is a star, proving the assertion.

In particular, for each fixed context A with R_A≤3/40 the strict inclusions of
B neighborhoods form an oriented star, with all arrows inwards or all
outwards by transitivity. For a maximal triangle-free extension these
inclusions correspond exactly to missing graph paths i→B→C→j.
Indeed if this path is absent, any B-neighbor of i could be joined
to j without creating a triangle, so is already a neighbor of j.
The converse is triangle freedom. Missing paths in the opposite
ordering give the reverse relation on the C neighborhoods. Thus
when this bound holds in each context, deleting at most one event
per context removes all inclusion pairs
from the original lists in both directions. The neighborhood lists
here are measured before any deletions.

### A quantitative cost for one star, with no small-R hypothesis

Suppose m transfers out of i to distinct leaves j vanish (or all m
reverse transfers vanish). Let u=9p_i and η_j=u−δ_j>0. For 1≤m<9,

    8(1−p_i) R_A ≥ ∑ η_j² + (∑ η_j^(3/2))²/(9−m)
                  ≥ m t² [1+m t/(9−m)],     t=(m−1)u/m.

Indeed K=Re J is skew and kills s, and its i row has entries on the
chosen leaves of like sign with magnitude at least η_j/4. The remaining
9−m entries off the diagonal must compensate their weighted sum.
Cauchy gives the squared cost of the compensation, using
s_j≥√η_j/3 and ∑_{remaining}p_j≤(9−m)/9. Also
‖K‖²_F≥2‖K e_i‖²/(1−p_i) by taking the projection of e_i to s⊥
as the first basis direction there. Finally ∑η_j≥(m−1)u since all
other deficits sum to u. Jensen gives the second line. Nine leaves
would contradict Ks=0. This estimate needs neither maximality nor
a small bound on R.

Run `python -S search/degree30/check_pair_floor.py` from the repository
root to check the scalar constants in the proof of (1).
