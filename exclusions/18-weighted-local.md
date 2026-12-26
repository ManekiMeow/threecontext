# Weighted restrictions on common neighbours

**Theorem 3.28b (strengthened).** Every three-context GHZ realization on
thirty events satisfies

    max_x |10 p_x − 1| > 1/200.

Equivalently, at least one probability lies outside [0.0995, 0.1005].
This is fifty times the radius of the [first bound](17-near-uniform.md).
All arguments work over ℝ or ℂ in any dimension. Sections 1–2 also give
constraints away from uniformity.

Write p_x = c_x for the probability of x, s_x = √p_x, g_x for the
rephased unit ray and p(S) = ∑_{x∈S} p_x. Every context sums to ψ with
weights s_x. The support graph uses the actual nonzero overlaps. For
two events i,j in A let m,n count their common neighbours in B,C.

## 1. Inequalities for arbitrary probabilities

Take real auxiliary vectors w, M_i for selected events i in A and v_z
for z in B,C. Require v_z·v_z′ = 0 on opposite sides if z,z′ have
disjoint sets of selected neighbours. On an incidence with i require
M_i·v_z = h_{i,X} constant on the side X containing z. Write
t_x = λp_x, f_x = √t_x g_x and Ψ = √λ ψ for any λ > 0. Then

    0 ≤ ‖−Ψ ⊗ w − ∑ f_i ⊗ M_i + ∑ f_z ⊗ v_z‖²
      = λ‖w‖² + ∑ t_i (‖M_i‖² + 2w·M_i − 2h_{i,B} − 2h_{i,C})
                + ∑ t_z (‖v_z‖² − 2w·v_z).                       (1)

Triangle freedom makes the B–C cross terms vanish. The overlaps of
f_i with the f_z on either side sum to t_i. This proves the identity
even when the individual overlaps are complex.

For two events i,j put P = p_i + p_j. Let U,V be the **masses** of their
common neighbours in B,C respectively. For any real k,a,b with a²+b²=1,

    P (1+2bk)²/(1+k²) + [1−(a+bk)²]U + [1−(a−bk)²]V ≤ 1.          (2)

Indeed use λ=1, w=(1,0) and M_i,M_j = r(1,±k) with r=(1+2bk)/(1+k²).
Use (1+a,±b) on the B-neighbours of i alone or j alone respectively,
(1+a+bk,0) on their common neighbours and zero elsewhere. On C negate
a. The private coefficients vanish and the dot products between
opposite private classes are zero. Substitution in (1) gives (2).

For example a=0, b=1 gives 5P ≤ 1+3(U+V) at k=2, and
4P + 7(U+V)/16 ≤ 1 at k=3/4. If P=2/9 the left side of (2) attains
one at a=0, b=1, k=1. Differentiating there in k and in a with
b=√(1−a²) gives U+V=1/6 and U=V, hence U=V=1/12.

## 2. Four rows with two missing intersections

Call two events in A a far pair if m=n=0. Suppose I,J are disjoint far
pairs in A. Take λ=10 and put D = 4 − ∑_{i∈I∪J} t_i. Each pair has
mass at most 1/5 by [Proposition 3.93(a)](13-pair-reduction.md), so D≥0.
For i in I, j in J, write T_ij for the sum of t_z on their common
neighbours in B∪C and k_ij for the number of these neighbours.

For any four real parameters τ_ij ≠ −3, (1) gives

    0 ≤ 10D + ∑_{i∈I,j∈J} [(τ_ij²+2τ_ij)(t_i+t_j)
                            − 24τ_ij T_ij/(3+τ_ij)²].             (3)

Indeed take w=(1,1,1,1), and choose M_i as the rows of a symmetric
matrix with diagonal 3, entry −1 between partners, and entry τ_ij
across the pairs. Each z meets at most one event of each pair. With
e_i the coordinate vectors, assign 0 for no incidence, 2e_i for
a single incidence i and 6(e_i+e_j)/(3+τ_ij) for a double incidence.
Every incident dot product is 6. The singleton coefficients vanish,
giving (3).

**Corollary for arbitrary probabilities on thirty events.** Two disjoint
far pairs in a context have total mass strictly below 2/5−1/810.
See [Section 6](#6-a-quantitative-deficit-for-two-far-pairs) for the
proof using separate weights on the four rows.

**A local version.** If |t_x−1| ≤ 0.0082 everywhere, there is at most
one far pair in each context. Indeed these pairs form a matching by
Proposition 3.93(a), since the total mass of events in A far from i
is at most 1−9p_i. For two pairs, take τ=−1/8 when k_ij ≤ 1 and
τ=1/8 otherwise. The coefficient of each t_i in (3), including 10D,
is negative. With ρ=0.0082 an upper bound on (3) is the sum over the
four entries of

    10ρ + 2(1−ρ)(τ²+2τ) + k_ij (−24τ+24ρ|τ|)/(3+τ)².

The two maxima at k_ij=1 and 2 are −1437281/84640000 and
−46817/100000000, both negative.

## 3. Consequences within the claimed interval

Assume now |10p_x−1| ≤ δ = 1/200 everywhere. We will also use the
fact that each endpoint i of a far pair i,i′ has degree three into
each other context. Put K=3s_i/(1−p_i′) and use E of Lemma 1.1. Since
Eψ=0, ‖E g_i‖²=(1−9p_i)/4 and ⟨g_i′,E g_i⟩=−3s_i s_i′/2, we have

    ε = E g_i + (K s_i′/2)(g_i′ − s_i′ ψ) ⟂ ψ,
    4‖ε‖²/K² = (1−p_i′)(1−9p_i−p_i′)/(9p_i) < 0.071².            (4)

For the neighbourhood S of i in either other context, the edge
formula and Π_S g_i′=0 imply Π_S g_i = K Π_S ψ + 2 Π_S ε.
Pair with ψ and use ‖Π_S ψ − p(S)ψ‖ ≤ 1/2. This gives
|p(S)−(1−p_i′)/3| ≤ ‖ε‖/K < 0.0355, forcing |S|=3.

Write (d,e) for the degrees of an event x into B,C. Take λ=10 in
Section 1. The sums S,T of f_z over the two neighbourhoods and
Ψ−S−T are mutually orthogonal. Their overlaps with f_x are t_x,t_x,−t_x.
With α=‖S‖², β=‖T‖² we get

    1 ≥ t_x (1/α + 1/β + 1/(10−α−β)).                             (5)

Here |α−d|≤dδ, |β−e|≤eδ. For d+e ≥ 10 the last term is already too
large. Put r=10−d−e ≥ 1. The right side is at least
(1−δ)/(1+9δ) times 1/d+1/e+1/r, excluding all triples with reciprocal
sum ≥ 7/6. Of the remaining triples, permutations of (2,3,5) also
fail. The tangent lines to the three reciprocals at d,e,r give the
lower bound

    (1−δ)[31/30 − δ(d|1/d²−1/r²| + e|1/e²−1/r²|)]
       ≥ (1−δ)(31/30 − 3δ/2) > 1.

Only permutations of (3,3,4) and (2,4,4) remain, giving six types.

## 4. Two- and three-row certificates

Take rows i,j of types (d,e),(f,g). In (1) replace every variable term
c t_x by its upper bound c⁺ = c + δ|c|. The constant 10‖w‖² is unchanged.
The table specifies weights b_i,b_j on private B-neighbours and c_i,c_j
on private C-neighbours. Use zero for neither and on common B-neighbours
use the unique b_* satisfying M_i·b_* = M_i·b_i and M_j·b_* = M_j·b_j,
likewise on C. In each row b_i·c_j = b_j·c_i = 0 as required.

| Case | w | M_i, M_j | b_i, b_j | c_i, c_j |
|---|---|---|---|---|
| I | (5,0) | (10,6),(10,−6) | (6,5),(6,−5) | (6,36/5),(6,−36/5) |
| II | (2,3) | (6,2),(2,9) | (5,0),(0,6) | (7,0),(0,7) |
| III | (7,4) | (15,3),(1,12) | (12,0),(−1,9) | (12,4/3),(0,8) |
| IV | (5,0) | (6,5),(6,−5) | (4,4),(4,−4) | (4,4),(4,−4) |
| V | (8,0) | (14,17),(14,−17) | (11,12),(11,−12) | (8,22/3),(8,−22/3) |
| VI | (4,0) | (10,8),(10,−8) | (6,8),(6,−8) | (5,15/4),(5,−15/4) |
| VII | (3,0) | (7,6),(7,−6) | (5,5),(3,−3) | (3,3),(5,−5) |
| VIII | (3,4) | (10,−2),(2,18) | (8,0),(3/2,9) | (5,−5/6),(0,13) |
| IX | (4,0) | (6,5),(6,−5) | (5,3),(5,−3) | (3,5),(3,−5) |

With B_k=‖b_k‖²−2w·b_k and similarly for C, the contribution from B,C is

    (d−m)B_i⁺ + (f−m)B_j⁺ + m B_*⁺ + (e−n)C_i⁺ + (g−n)C_j⁺ + n C_*⁺.

Adding the first two terms of (1) with the same coefficient bounds
gives the following upper bounds. The endpoint column gives d,e,f,g
followed by m,n at a maximum of this affine expression over the stated
ranges. All degrees are at most four.

| Case | Degree conditions | Common counts | Endpoint | Upper bound |
|---|---|---|---|---|
| I | e,g ≤ 3 | m,n ≥ 2 | 4343,22 | −36861/62500 |
| II | d=g=4, e,f ≤ 3 | m ≥ 2, n ≥ 3 | 4334,23 | −148233/25000 |
| II | d=g=4, e ≤ 2, f ≤ 3 | m,n ≥ 2 | 4234,22 | −3453/1000 |
| III | d=e=4, f ≤ 3 | m,n ≥ 2 | 4434,22 | −16787909/6265800 |
| IV | d=e=f=g=4 | m,n ≥ 2 | 4444,22 | −173/180 |
| V | 24,24 | m=0, n ≤ 1 | 2424,01 | −109919/29400 |
| VI | 24,24 | m ≥ 1 | 2424,14 | −8759/1250 |
| VII | 24,42 | m+n ≥ 2 | 2442,02 | −2629/11760 |
| VIII | 24,42 | m=0, n=1 | 2442,01 | −480417/846400 |
| IX | 43,43 | m ≤ 1, n ≥ 2 | 4343,12 | −6719/1440 |

For example, the coefficients of m,n are nonpositive in I–IV and
equal and negative in VII. The endpoint in VI uses the positive
coefficient of n. A negative upper bound contradicts (1).

* By I–IV, after exchanging sides or rows, m,n ≥ 2 requires opposite
  (4,3),(3,4) types and m=n=2.
* By V–VIII, two (2,4) events satisfy m=0, n≥2. Opposite (2,4),(4,2)
  types cannot coexist. For m+n=1 exchange rows and sides together
  if necessary, and m=n=0 would require two (3,3) rows.
* By I and IX, two (4,3) events share at most one C-neighbour.

Pairs with m,n ≥ 2 form a matching. Otherwise take a (4,3) event i and
two (3,4) partners j,k, exchanging sides if necessary. Use the three-row
weights of [Section 3 of the uniform proof](15-uniform-exclusion.md#3-the-opposite-pairs-form-a-matching).
The triple counts satisfy p_B ≤ 1 by the last bullet and p_C ≤ 2.
In that proof's side formula replace c_t and b²−16b by their plus
values, including the row cross terms in the three row coefficients
−990,−660,−660 before taking their plus values. The coefficients of
both triple counts are positive. Substitution at p_B=1, p_C=2 gives
−11420691/824180 as an upper bound on the squared norm, impossible.

## 5. Counting

Use the notation of [Section 4 of the uniform proof](15-uniform-exclusion.md#4-counting-across-contexts).
In A let s_A count the types (2,4),(4,2), v_A count (3,4),(4,3) and
w_A count (4,4). The double count there uses only the six degree types
and triangle freedom, hence for L_A = ∑_{i<j in A}(m−1)(n−1),

    ∑_A L_A ≥ ∑_A (5 + v_A/2 + 2w_A − 2s_A).

Each context has at most one far pair. The other positive contributions
are a matching of opposite types contributing at most v_A/2. Every
pair among the s_A events contributes at most −1. Thus

    L_A ≤ 1 + v_A/2 − binom(s_A,2).

The corresponding summand in the lower bound exceeds this by at least
4−2s_A+binom(s_A,2) ≥ 1 for every integer s_A ≥ 0. This contradiction
proves Theorem 3.28b. ∎

## 6. A quantitative deficit for two far pairs

Retain the notation of Section 2 in a (10,10,10) realization. We show
D>1/81 with no restriction on the probabilities. Write the sum of the
two t values on a far pair as 2−d. Then 9t_i+t_i′ ≤ 10 for partners
i,i′ gives 1−9d/8 ≤ t_i ≤ 1+d/8. Across pairs, t_i+t_j ≥ 2−9D/8.
Suppose D ≤ 1/81 and order the pairs so that the first has d ≤ 1/162.

The first pair has at most six neighbours in B combined, and likewise in C.
Indeed take only these two rows, w=(1,1), M with diagonal 3 and off-diagonal
−1. Assign (2+a)e_i to each B-neighbour of i and 2e_i on C. Assign zero
to events meeting neither row. With Q the combined t-mass in B, (1) gives

    0 ≤ 10d + 2a(Q−3(2−d)) + a²Q       for all real a.

Hence (Q−3(2−d))² ≤ 10dQ, which implies Q<20/3 because at 20/3 the left
minus the right is decreasing in d up to d=1/162, where the difference
is 169/2916. The difference increases with Q for Q≥20/3.
Seven events in B would have Q ≥ 20/3 by t_z ≤ 10/9. This proves the claim.

The four cross pairs ij have one row in each far pair. Every z in B∪C
meets no such row, a single one (private), or a cross pair (shared).
If some cross pair is itself far, one row i has two far
partners of total probability P. Proposition 3.93(a) gives P ≤ 1−9p_i,
impossible since each of the four t_i ≥ 71/72.
Call a cross pair sparse if exactly one z meets both. Mark all sparse
pairs, stopping at two. Put s equal to the number marked.
Select 2−s rows of the first far pair with at most 2(2−s) private
neighbours in total. For s=0 the shared neighbours number at least eight,
so at most four of the first pair's twelve neighbours are private. For
s=1 at least seven are shared, so some row has at most two private.
For s=2 there is nothing to select.

Take w the four-vector of ones and M with diagonal 3, entry −1 between
partners, and the following cross entries. Orient each cross pair i,j from the
first far pair to the second. Set a_i=1/10 for a selected row, 0
otherwise. Set M_ij=M_ji=−1/8 on marked pairs and M_ij=3a_i/2, M_ji=0
on unmarked pairs. Give private neighbours of row i weight (2+a_i)e_i.
For a shared neighbour of i,j give weight b e_i+c e_j with

    3b+M_ij c=3(2+a_i),   M_ji b+3c=6.

This makes (1) applicable with h_i=3(2+a_i) on either side. Give weight
zero to all others. The squared norm is

    10D − ∑_i 12a_i t_i + ∑_i (2+a_i)a_i R_i
       + ∑_{ij cross} [F(M_ij)t_i + F(M_ji)t_j + (G(b)+G(c)) T_ij],

where R_i,T_ij are the t-masses of private and shared neighbours,
F(x)=x²+2x, G(x)=x²−2x.

First assign to every cross pair the unmarked weights. Then b=c=2, so the last
sum amounts to 2F(3/20)t_i per selected row. Combined with the preceding
two sums, the total contribution is at most 2−s times

    (−111/200)(143/144) + (21/100)(20/9) = −811/9600.

Indeed t_i ≥ 143/144 on the first pair and the total private count was
chosen accordingly. Now changing a marked pair from unmarked to marked
decreases the squared norm by more than 5/81. To see this, if a_i=0 the
change is at most

    (−15/64)(2−9D/8) + (192/529)(10/9) ≤ −50555/812544 < −5/81,

using t_i+t_j ≥ 2−9D/8, b=c=48/23 and T_ij ≤ 10/9. If a_i=1/10,
then b=6288/2875 and c=6012/2875. The change is even smaller since

    [G(b)+G(c)−192/529](10/9) < (129/400)(143/144) ≤ F(3/20)t_i.

Thus the norm squared is strictly below 10D−2(5/81) ≤ 0, impossible. ∎

## Verification

[Exact arithmetic checker](../search/weighted30_local.py) for the
constant bounds, signs, endpoints and three- and four-row certificates, run with
`python search/weighted30_local.py`. No support enumeration is needed.
