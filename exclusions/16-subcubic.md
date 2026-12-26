# Pair supports of maximum degree three

**Proposition 3.22a.** In any (10,10,10) realization, a pair with all degrees at most three has
at least four vertices of degree three on each side and at least 23 edges. With 23 edges the
two degree sequences are both (1,2,2,2,2,2,3,3,3,3). With 29 edges the pair must contain a four-cycle.
The [cubic exclusion](14-pair-reflection.md) already rules out 30 edges. All statements allow
unequal probabilities and complex vectors in arbitrary dimension.

## A stochastic test on disjoint neighbourhoods

Fix any pair A,B in a three-context GHZ realization with positive probabilities and |A|=10. Let H be its
actual bipartite support, h_j the incidence column of j in B and k_j its degree. Join two distinct
vertices of A in U when their neighbourhoods in B are disjoint.

Suppose P is nonnegative, symmetric, row-stochastic and supported on U (diagonal zero). Write p,q for the
probabilities in A,B. For 0 < γ < 1 we have the following necessary inequality.

    1 + γ²/(1−γ²) ∑_i p_i (P²)_{ii} ≥ ∑_j q_j a(k_j),
    a(k) = 1/[10(1+γ)] + (1+k/10)²/[k−(1+γ)k²/10].                 (*)

Indeed with the notation of the [reflection proof](14-pair-reflection.md), F=A†R_C B is a contraction.
For each column j let g_j=D_s F e_j/t_j, a complex vector on A. Then 1ᵀg_j=1 by F†s=t, and h_jᵀg_j=−1
since F equals −Y on the edges and Y†s=t. Also ∑_j q_j g_j g_j† ≤ diag p. Set R=I+γP and L=R⁻¹. Since the
neighbours of j are independent in U we have h_jᵀ P h_j=0. In particular 1≤k_j≤5, as an independent set
sends all its stochastic mass into its complement. In the L inner product the two constraints have
orthogonal representing vectors R1 and R(h_j−(k_j/10)1), whose squared norms are 10(1+γ) and
k_j−(1+γ)k_j²/10. Bessel gives g_j†L g_j≥a(k_j). Summing with weights q_j gives an upper bound p·diag L
on the total by taking the trace against L. The Neumann series for L has nonpositive odd contributions on
the diagonal, and P^{2m}≤P² in PSD order for m≥1. This proves (*).

Two consequences:

* For γ=1/2, a(k)≥12/11 for all k=1,...,5. Thus the sum of the nine largest diagonal entries of P² must
  be at least 27/11 by the probability cap p_i≤1/9. In particular U cannot support a stochastic P with
  entries ≤1/4 (then each diagonal is ≤1/4). This holds for arbitrary |B| and degrees.
* For γ=1/3 and B having at most three degree-3 events, a(3)=73/72 and a(k)≥93/88 at all other k. Since
  q_j≤1/9, the right side is at least (73/72+2·93/88)/3=2477/2376>25/24. Thus U cannot support a
  stochastic P with entries ≤1/3.

## Consequence for subcubic pairs in (10,10,10)

Any subcubic pair has at least 23 edges. We first show that each side has at least four degree-three events.

Suppose instead the side B has at most three degree-three events. In each context at most one event has
degree one toward the other by [Proposition 3.83](13-pair-reduction.md). Since the number of edges is
20+n₃−n₁ on either side, A has at most four degree-three events.

Each vertex of U has degree at least 3 because three neighbours cover at most six other rows. For any
x-element subset X⊆A the sum z_X of its U-degrees is at least 7x−13. Indeed
z_X≥9x−∑_{i∈X,j∈N_B(i)}(k_j−1). The number of incidences is at most 2x+4, and at most nine of these
incidences have k_j=3. For x=5 we can sharpen this to z_X≥23. Equality at 22 would require all nine
high-degree incidences inside X, without any pair of X covered twice. But three edge-disjoint triangles
in K₅ are impossible, since they leave one edge uncovered, violating parity.

In the bipartite double cover of U, assign unit capacities to each allowed arc. A 3-regular spanning
subgraph exists iff for X,Y⊆A,

    e_U(X,Y) = ∑_{i∈X,j∈Y} U_{ij} ≥ 3(x+y−10),     x=|X|, y=|Y|.

This follows from the integral max-flow theorem with capacities three from the source to each row and
from each column to the sink. By symmetry take x≤y and x+y>10. We have e_U(X,Y)≥z_X−x(10−y). It suffices
that z_X ≥ 3x+(x−3)(10−y). For x≤3 use z_X≥3x. For x=4,...,10 the required bound is at most
15,23,30,33,34,33,30 respectively. Our bounds suffice except x=y=6. There z_X≥29 gives e_U(X,Y)≥5. For
X=Y the count is even, while for X≠Y at least one potential arc of X×(A∖Y) is a missing self-loop. Either
gives the required six.

Symmetrizing the 3-regular subgraph incidence D gives P=(D+Dᵀ)/6, which violates (*). Thus both sides
must have at least four degree-three events. The claimed edge and equality consequences follow.

For 23 edges in the remaining profile, each degree-one probability exceeds 1/96. On the other nine
vertices of the same side at most 4·3+5=17 pairs are covered toward the other context, so at least 19 are
disjoint. A graph on nine vertices with matching number at most two has at most 16 edges. Indeed, take a
maximum matching of size two. The other five vertices have no internal edges and send at most five edges
to each matched pair (otherwise there is an augmenting path). The four matched vertices contribute at
most six internal edges. With at most one matching edge the bound is immediate. Three disjoint pairs thus
have total probability deficit >3·(2/9−7/32)=1/96 by [Theorem 3.20](04-support-structure.md). The sum of
deficits over the nine vertices is exactly the omitted probability. Consequently the γ=1/3 argument still
excludes a 3-factor of the double cover, since 93/88+(4/9)(73/72−93/88)+(1/96)(153/104−93/88)>25/24,
where a(1)=153/104.

## A pair one edge short of cubic

**Claim.** Suppose two positive ten-event contexts have a nonorthogonality
matrix H with maximum degree three and 29 edges. If H has no four-cycle, the
pair cannot occur, whatever the dimension or size of the third context.

**Proof.** Write a and b for the unique degree-two row and column, x and y
for their indicator vectors, α = H_ab, and h = Hy. Use the same reflection F
as in [the reflection bound](14-pair-reflection.md). Its weighted row and column sums are s and t, since
R_C ψ = ψ.
With the modified test matrix

    T = J/2 − H − (x 1ᵀ + 1 yᵀ)/16,

the weighted sum of T_ij F_ij is 3/2 − (p_a + q_b)/16. Apply the same SVD
argument as in (2), and upper-bound the square root by the same polynomial
f(t) = (44+75t−12t²+t³)/108 as in that proof. With M = TTᵀ, define the diagonal scores

    P_i = (108 f(M))_ii − 108(3/2 − x_i/8).

Defining Q_j by transposition, this gives 0 ≤ p·P + q·Q. Thus it suffices to
show that ∑ P_i − min P_i < 0 for each orientation, since each probability is at
most 1/9. If one orientation has the exceptional configuration below,
test (3) suffices for the entire pair.

### Local counts

Let G = 2I + J − HHᵀ. This is the adjacency matrix of the graph of row pairs
with no common column, with a loop added at a. Thus G1 = 3·1 + 3x + h.
On the other nine rows, denote its induced graph by D. Let V be the
4−α rows sharing a column with a, and W the remaining 5+α rows. Put

    z = |V ∩ supp h|,   e = |E(D[V])|,   r = |E(D[W])|,   t = #triangles in D.

The degree in D at i is 2 + 1_V(i) + h_i. Subtract the degree sums on V and W
to get r = e + 2α − z. The two columns at a partition V into two independent
sets of sizes 2 and 2−α. Thus e ≤ 4−2α. When α=1, z=1.

When α=0 and z≤1, equality e=z is impossible. Indeed W would be a five-set
with all pairs covered. Of the seven three-point columns avoiding a, none
contains three V-points since two would share a column through a. Exactly
4−e of these columns contain two V-points, counting the remaining pairs of V.
The seven columns contain 8−z V-incidences, so exactly z contain one V-point
and three lie inside W. Three edge-disjoint triangles in K₅ are impossible,
since they would leave one edge but all uncovered degrees must be even.

### A boundary configuration

If α=1 and e=0, V consists of u,v on one column through a, and w on b. Both
pairs uw and vw must occur in triples, with distinct third points in W. One more
triple through each of u and v supplies one W-pair apiece. The four remaining
columns are triples in W. They cover K₆ except three edges (the two W-pairs
and the one D-edge in W). Each uncovered degree is odd, so these edges form
a perfect matching. Hence every W-point belongs to two of those four triples,
and the two third points on uw and vw form the remaining matching pair.
The four triples choose one point per matching pair. Up to swapping the
points of the pair supplied by u, they are the even-parity choices, since
each combination on any two matching pairs occurs exactly once. Labelling
a,u,v,w as 0,1,2,3 gives the columns

    03, 012, 134, 235, 167, 289, 468, 479, 569, 578.

Here the rational test (3) of the reflection bound gives 172141/38049 > 9/2, excluding this pair (and its
transpose).

### Moment calculation for all remaining counts

Set U = [1,x,h], C = [[113,97,16],[97,−22,0],[16,0,0]]/256.
Direct expansion gives M = 2I − G + UCUᵀ. Write L = UᵀU, K = UᵀGU,

    A = 39C − 6CLC + CLCLC − CKC,   B = 12C − 2CLC.

For row i write u,v,w for the transposed i-th rows of U, GU, G²U.
Then expand 108 f(2−t) = 154 − 39t − 6t² − t³ at G−UCUᵀ to obtain

    P_i = 154 − 39x_i − 6(G²)_ii − (G³)_ii − 108(3/2 − x_i/8)
          + uᵀAu + vᵀBu + 2wᵀCu + vᵀCv.

Summing uses tr G² = 35, tr G³ = 1 + 3|W| + 6r + 6t. The remaining
trace terms give tr(AL + BK + 3C UᵀG²U). All needed entries of these
three small Gram matrices follow from G1 = 3·1 + 3x + h, Gx = x + 1_W,
xᵀGh = 2−z and hᵀGh = α.

For lower bounds on P_i, (G²)_ii = (G1)_i. At a,

    (G³)_aa = 1 + 2|W| + 2r,
    (G²h)_a ≥ 2−z + |W| α + 4z − 2e.

Indeed the z vertices of V meeting b have degree four in D and at most
2e incidences within V. For i≠a put b_i = 1_V(i), d_i = 2+b_i+h_i and
let m_i,n_i count D-neighbours in V and in supp h, respectively. Then

    (G³)_ii ≤ (1−b_i)(1 + 2 min(d_i,r)) + 2t,
    (Gh)_i = α(1−b_i) + n_i,
    (G²x)_i = 1−b_i + d_i−m_i,
    (G²h)_i ≥ (1−b_i)(2−z) + α(d_i−m_i) + d_i h_i.

The first line counts closed walks through a and triangles of D. The last
uses (D²)_{ii} = d_i. The coefficient of (G²h)_i is positive. The resulting
lower bound is affine in m_i,n_i because C_23 = C_33 = 0. Use the endpoints

    0 ≤ n_i ≤ 2−α−h_i,
    0 ≤ m_i ≤ min(2,e) if i∈V,    max(0,d_i−r) ≤ m_i ≤ d_i if i∈W.

The term −6t in the trace absorbs the −2t in each individual lower bound
when subtracting a single minimum. Setting t=0 therefore bounds the result
from above. The exact rational calculation in [subcubic_moments.py](../search/subcubic_moments.py) gives
these strict upper bounds for ∑ P_i − min P_i.

| α | z | e | upper bound |
|---|---|---|---|
| 0 | 0 | 1,…,4 | −3 |
| 0 | 1 | 2,…,4 | −4 |
| 0 | 2 | 2,…,4 | −9/10 |
| 1 | 1 | 1,2 | −17/10 |

The same argument applies to the transpose. This contradicts the reflected
inequality, as required. ∎


## Reproduction

The checker evaluates the small rational inequalities and the single forced
boundary configuration. It does not generate graphs. Run with SymPy installed.

```sh
python search/subcubic_moments.py
```
